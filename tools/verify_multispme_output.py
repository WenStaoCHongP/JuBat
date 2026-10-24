"""Verify the reviewed multi-SPMe output candidate; never edit source or baselines.

Run from any directory. Evidence is written to output/verify_multispme_output.
--compare-only rechecks completed runs without rerunning Julia.
--resume reuses completed runs after a documented probe-only correction.
"""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]
out = root / "output" / Path(__file__).stem
parent = root / "output/m7_m8_reuse_20261025"
compare_only = "--compare-only" in sys.argv[1:]
resume = "--resume" in sys.argv[1:]
sha = lambda b: hashlib.sha256(b).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=root)


def save(name, value):
    (out / name).write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


out.mkdir(parents=True, exist_ok=True)
head = git("rev-parse", "HEAD").decode().strip()
assert head == "9359fe195375c83db424b951bf7f6d98dc222d4a", head
saved = json.loads((parent / "identity_before.json").read_text(encoding="utf-8"))["files"]
paths = [p for p in saved if p.startswith("src/") or p in ("Project.toml", "Manifest.toml", "example/testexample.jl")]
checks = []
for p in paths:
    blob = git("show", "HEAD:" + p)
    variants = [sha(blob), sha(blob.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))]
    actual = (root / p).read_bytes()
    if actual.replace(b"\r\n", b"\n") == blob.replace(b"\r\n", b"\n"):
        variants.append(sha(actual))
    checks.append(dict(path=p, passed=saved[p] in variants))
save("parent_identity_check.json", checks)
assert checks and all(c["passed"] for c in checks), "Saved parent is not HEAD"

source_snapshot = out / "parent"
probe = "test/test_multispme_output.jl"
reference_file = out / "parent_probe.bin"
jobs = [
    ("parent_probe", [probe, "reference", str(source_snapshot), str(reference_file)]),
    ("candidate_probe", [probe, "candidate", str(root), str(reference_file)]),
    ("activity", ["test/test_review_p1_activity.jl"]),
    ("voltage", ["test/test_review_p1_voltage_consistency.jl", "regression"]),
    ("history", ["test/test_history_update.jl"]),
    ("candidate_60s", ["example/testexample.jl"]),
]
protected = ["AGENTS.md", "Simplify/baseline/czm_cycling_n20_halfcycle75/source_snapshot/src/.DS_Store"]
inputs = sorted(set(paths + protected + [j[1][0] for j in jobs] + [
    "tools/verify_multispme_output.py", "tools/verify_coupling_time75.py",
    "tools/validate_case_batch_c_trace.jl", "test/fixtures/review_p1_voltage_consistency/state.jls",
] + git("diff", "--name-only").decode().splitlines()))


def identity():
    return {p: sha((root / p).read_bytes()) for p in inputs}


if compare_only:
    before = json.loads((out / "identity_before.json").read_text(encoding="utf-8"))["files"]
else:
    assert resume or not (out / "commands.json").exists(), "Preserve previous attempt before rerunning"
    if resume:
        previous_inputs = json.loads((out / "identity_before.json").read_text(encoding="utf-8"))["files"]
        changed = {p for p,h in previous_inputs.items() if sha((root/p).read_bytes()) != h}
        assert changed <= {probe, "tools/verify_multispme_output.py", "README.md"}, changed
        assert (out / "initial_candidate_probe.log").is_file(), "Preserve the failed attempt first"
    before = identity()
    save("identity_before.json", dict(head=head, branch=git("branch", "--show-current").decode().strip(), files=before,
         staged_diff_sha256=sha(git("diff", "--cached"))))
    (out / "source.diff").write_bytes(git("diff", "--", "src"))
    extracted = {}
    for p in git("ls-files", "src").decode().splitlines():
        data = git("show", "HEAD:" + p)
        dest = source_snapshot / p
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        extracted[p] = sha(data)
    save("parent_snapshot.json", dict(head=head, files=extracted))

env = os.environ.copy()
env.update(OPENBLAS_NUM_THREADS="1", JULIA_NUM_THREADS="1", GKSwstype="100")
julia = ["C:/Users/user/AppData/Local/Programs/Julia-1.11.2/bin/julia.exe", "-t1", "--startup-file=no", "--project=."]
commands = json.loads((out / "commands.json").read_text(encoding="utf-8"))["commands"] if resume else {}
exits = {}
for name, args in jobs:
    completed_before = resume and (out / (name + ".exit")).is_file() and int((out / (name + ".exit")).read_text()) == 0
    if compare_only or completed_before:
        exits[name] = int((out / (name + ".exit")).read_text())
        print("Reusing " + name + " exit=" + str(exits[name]), flush=True)
    else:
        commands[name] = julia + args
        save("commands.json", dict(commands=commands, environment={k: env[k] for k in ("OPENBLAS_NUM_THREADS", "JULIA_NUM_THREADS", "GKSwstype")}))
        print("Starting " + name, flush=True)
        with (out / (name + ".log")).open("wb") as stream:
            completed = subprocess.run(commands[name], cwd=root, env=env, stdout=stream, stderr=subprocess.STDOUT)
        exits[name] = completed.returncode
        (out / (name + ".exit")).write_text(str(completed.returncode), encoding="utf-8")
        print(name + " exit=" + str(completed.returncode), flush=True)
    assert exits[name] == 0, name + " failed; see log"

spec = importlib.util.spec_from_file_location("verify", root / "tools/verify_coupling_time75.py")
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)
log = parent / "candidate_60s.log"
metrics = {}
for key, pattern in verify.PATTERNS.items():
    matches = re.findall(pattern, log.read_text(encoding="utf-8-sig"))
    assert len(matches) == 1, key
    metrics[key] = matches[0]
metrics["exit_code"] = (parent / "candidate_60s.exit").read_text().strip()
(out / "parent_metrics.toml").write_text("[metrics]\n" + "".join(f"{k} = {json.dumps(v)}\n" for k,v in metrics.items()), encoding="utf-8")
results = {}
for name, ref in [("parent", out / "parent_metrics.toml"), ("formal75", root / "Simplify/baseline/testexample_czm75/metrics.toml")]:
    cmd = [sys.executable, "-X", "utf8", str(root / "tools/verify_coupling_time75.py"), "text", "--reference", str(ref),
           "--candidate", str(out / "candidate_60s.log"), "--exit-code", str(out / "candidate_60s.exit")]
    completed = subprocess.run(cmd, cwd=root, capture_output=True)
    (out / ("comparison_" + name + ".json")).write_bytes(completed.stdout)
    (out / ("comparison_" + name + ".stderr")).write_bytes(completed.stderr)
    assert completed.returncode in (0,1), completed.stderr
    results[name] = json.loads(completed.stdout)
after = identity()
save("identity_after.json", after)
save("receipt.json", dict(parent_head=head, parent_identity_matches=len(checks), exits=exits,
    identity_stable=before == after, parent_log_sha256=sha(log.read_bytes()), results=results))
assert before == after, "Candidate or protected files changed during validation"
assert results["parent"]["passed"] == results["parent"]["total"] == 21, "Parent text regression"
previous = json.loads((parent / "comparison_formal75.json").read_text(encoding="utf-8"))
assert results["formal75"]["checks"] == previous["checks"], "New formal-baseline difference"
print(json.dumps({name: [r["passed"],r["total"]] for name,r in results.items()}), flush=True)
