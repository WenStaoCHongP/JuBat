using SHA, Tar

const HISTORICAL_COMMIT = "b1a92580972adaa7dc961622e7eaeb655743b88f"
const FIXTURE_SHA256 = "14b45ad178102ea21c3caa2093cbd365971bc6799291e43a08cab58f29ef7f5f"

function run_historical_voltage_regression()
    VERSION == v"1.11.2" || error("Historical voltage regression requires Julia 1.11.2.")
    repo = normpath(joinpath(@__DIR__, ".."))
    test_path = "test/test_review_p1_voltage_consistency.jl"
    fixture_path = "test/fixtures/review_p1_voltage_consistency/state.jls"
    fixture = read(joinpath(repo, fixture_path))
    bytes2hex(sha256(fixture)) == FIXTURE_SHA256 ||
        error("Frozen voltage fixture SHA-256 mismatch at $fixture_path.")

    git_exe = Sys.which("git")
    isnothing(git_exe) && error("Historical voltage regression requires local Git.")
    safe_directory = replace(repo, '\\' => '/')
    git = addenv(`$git_exe -c safe.directory=$safe_directory -C $repo`, "GIT_NO_LAZY_FETCH" => "1")
    success(`$git cat-file -e $(HISTORICAL_COMMIT * "^{commit}")`) ||
        error("Missing local historical Git commit $HISTORICAL_COMMIT. Use a checkout containing its objects.")

    mktempdir(; prefix="JuBat voltage history ") do directory
        bundle = joinpath(directory, "history.tar")
        source = joinpath(directory, "checkout")
        run(`$git archive --format=tar --output=$bundle $HISTORICAL_COMMIT src Project.toml Manifest.toml $test_path`)
        Tar.extract(bundle, source)
        frozen_path = joinpath(source, fixture_path)
        mkpath(dirname(frozen_path))
        write(frozen_path, fixture)

        println("Historical voltage regression at ", HISTORICAL_COMMIT)
        println("Frozen fixture SHA-256 ", FIXTURE_SHA256)
        flush(stdout)
        julia = Base.julia_cmd()
        cmd = Cmd(`$julia --threads=1 --startup-file=no --project=$source $test_path regression`; dir=source)
        load_path = Sys.iswindows() ? "@;@stdlib" : "@:@stdlib"
        run(addenv(cmd, "OPENBLAS_NUM_THREADS" => "1", "GKSwstype" => "100",
            "JULIA_LOAD_PATH" => load_path, "JULIA_PKG_OFFLINE" => "true"))
    end
end

run_historical_voltage_regression()
