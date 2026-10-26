# Fixed-base test bridge: retain serialized parameter closure types, then load
# the reviewed production methods. No snapshot field or solver input is rebuilt.
function arc_bridge_ast(x)
    x isa LineNumberNode && return nothing
    x isa Expr || return x
    return Expr(x.head,(arc_bridge_ast(a) for a in x.args if !(a isa LineNumberNode))...)
end

function arc_bridge_unwrap(x)
    if x isa Expr && x.head==:macrocall &&
            x.args[1] in (GlobalRef(Core,Symbol("@doc")),Symbol("@doc"))
        return x.args[end]
    end
    return x
end

function arc_bridge_statements(path)
    parsed=Meta.parseall(read(path,String);filename=path)
    return [x for x in parsed.args if !(x isa LineNumberNode)]
end

function arc_bridge_positional(signature)
    signature isa Expr || return signature
    if signature.head==:call
        return Expr(:call,(arc_bridge_ast(a) for a in signature.args
            if !(a isa Expr && a.head==:parameters))...)
    end
    return Expr(signature.head,(arc_bridge_positional(a) for a in signature.args)...)
end

function arc_bridge_signatures(statements)
    signatures=String[]
    for statement in statements
        x=arc_bridge_unwrap(statement)
        x isa Expr || continue
        if x.head==:function || (x.head==:(=) && x.args[1] isa Expr &&
                x.args[1].head in (:call,:where))
            push!(signatures,repr(arc_bridge_positional(x.args[1])))
        end
    end
    return sort!(signatures)
end

function arc_load_frozen_base_then_candidate(root,out,input,run_id)
    base="fad98ae3d6441b49e4e7da2ae76e2efd084a2786"
    bridge=joinpath(root,".codex-build","arc_frozen_bridge_20261025",run_id)
    ispath(bridge) && error("Bridge export already exists: $bridge")
    mkpath(bridge)
    archive=joinpath(bridge,"base_src.tar")
    run(`git -c core.autocrlf=false -C $root archive --format=tar --output=$archive $base src`)
    run(`tar -xf $archive -C $bridge`)
    base_sources=Dict{String,String}()
    for (directory,_,files) in walkdir(joinpath(bridge,"src")), file in files
        path=joinpath(directory,file)
        relative=replace(relpath(path,bridge),'\\'=>'/')
        expected=read(`git -C $root show $(base*":"*relative)`)
        read(path)==expected || error("Base export differs: $relative")
        base_sources[relative]=bytes2hex(sha256(expected))
    end
    solver_parts=("src/CzmSolveCommon.jl","src/CzmSolveBasic.jl",
        "src/CzmSolveLoadSubstep.jl","src/CzmSolveArcLength.jl")
    solver_paths=(solver_parts...,"src/CzmSolve.jl")
    candidate_paths=("src/Materialmatrix.jl","src/czm.jl",solver_paths...)
    candidate_statements=Dict(p=>arc_bridge_statements(joinpath(root,p)) for p in candidate_paths)
    expected_includes=[Expr(:call,:include,basename(p)) for p in solver_parts]
    facade_includes=[s for s in candidate_statements["src/CzmSolve.jl"]
        if s isa Expr && s.head==:call && s.args[1]==:include]
    facade_includes==expected_includes || error("Unexpected CZM solver include order or count")
    helper_migrations=(
        (name=:cylindrical_arc_predictor,
         old=:(cylindrical_arc_predictor(tangent::Vector{Float64},load_start::Float64,
            step_size::Float64,previous_u_tangent::Union{Nothing,Vector{Float64}},
            previous_lambda_tangent::Float64,arc_length_alpha::Float64)),
         new=:(cylindrical_arc_predictor(tangent::Vector{Float64},load_start::Float64,
            step_size::Float64,previous_u_tangent::Union{Nothing,Vector{Float64}})),
         types=:(Tuple{Vector{Float64},Float64,Float64,Union{Nothing,Vector{Float64}},Float64,Float64}),
         keyword=false),
        (name=:cylindrical_arc_bordered_predictor,
         old=:(cylindrical_arc_bordered_predictor(K_bc::SparseMatrixCSC{Float64,Int64},
            F_load_bc::Vector{Float64},previous_u::Vector{Float64},previous_lambda::Float64,
            radius::Float64,arc_length_alpha::Float64)),
         new=:(cylindrical_arc_bordered_predictor(K_bc::SparseMatrixCSC{Float64,Int64},
            F_load_bc::Vector{Float64},previous_u::Vector{Float64},radius::Float64)),
         types=:(Tuple{SparseMatrixCSC{Float64,Int64},Vector{Float64},Vector{Float64},Float64,Float64,Float64}),
         keyword=true),
        (name=:cylindrical_arc_correction,
         old=:(cylindrical_arc_correction(delta_u::Vector{Float64},delta_u_R::Vector{Float64},
            delta_u_F::Vector{Float64},load_progress::Float64,load_start::Float64,
            radius_sq::Float64,direction_u::Vector{Float64},direction_lambda::Float64,
            arc_length_alpha::Float64)),
         new=:(cylindrical_arc_correction(delta_u::Vector{Float64},delta_u_R::Vector{Float64},
            delta_u_F::Vector{Float64},radius_sq::Float64,direction_u::Vector{Float64})),
         types=:(Tuple{Vector{Float64},Vector{Float64},Vector{Float64},Float64,Float64,
            Float64,Vector{Float64},Float64,Float64}),keyword=false),
        (name=:ndof_bc_row,old=:(ndof_bc_row(A::SparseMatrixCSC{Float64,Int64})),
         new=nothing,types=:(Tuple{SparseMatrixCSC{Float64,Int64}}),keyword=false))
    skipped=Dict{String,Vector{String}}()
    signature_audit=Dict{String,Any}()
    for relative in ("src/Materialmatrix.jl","src/czm.jl","src/CzmSolve.jl")
        original=arc_bridge_statements(joinpath(bridge,relative))
        paths=relative=="src/CzmSolve.jl" ? solver_paths : (relative,)
        candidate=vcat((candidate_statements[p] for p in paths)...)
        original_signatures=arc_bridge_signatures(original)
        candidate_signatures=arc_bridge_signatures(candidate)
        removed=setdiff(original_signatures,candidate_signatures)
        migrations=relative=="src/CzmSolve.jl" ? helper_migrations : ()
        migrated=String[]
        for migration in migrations
            old=repr(arc_bridge_positional(migration.old))
            old in original_signatures && !(old in candidate_signatures) ||
                error("Frozen helper migration mismatch: $(migration.name)")
            migration.new===nothing || repr(arc_bridge_positional(migration.new)) in candidate_signatures ||
                error("Candidate helper migration missing: $(migration.name)")
            push!(migrated,old)
        end
        sort(removed)==sort(migrated) || error("Candidate removed unreviewed positional methods: $relative $removed")
        signature_audit[relative]=Dict("base_positional_signatures"=>original_signatures,
            "candidate_positional_signatures"=>candidate_signatures,"removed"=>removed,
            "reviewed_helper_migrations"=>migrated,
            "keyword_parameters_excluded"=>true)
        for path in paths
            skipped[path]=String[]
            for statement in candidate_statements[path]
                declaration=arc_bridge_unwrap(statement)
                if declaration isa Expr && declaration.head in (:struct,:const)
                    ast=arc_bridge_ast(statement)
                    any(arc_bridge_ast(x)==ast for x in original) ||
                        error("Type/const declaration changed: $path $(repr(ast))")
                    push!(skipped[path],repr(ast))
                end
            end
        end
    end
    isdefined(Main,:JuBat) && error("Bridge requires a fresh Main without JuBat")
    Base.include(Main,joinpath(bridge,"src","JuBat.jl"))
    Base.invokelatest(JuBat.ChooseCell,"Jellyroll")
    Base.invokelatest(JuBat.ChooseCell,"Jellyroll")
    snapshot=Base.invokelatest(open,deserialize,input)
    snapshot_before=arc_frozen_bytes(snapshot)
    base_world=Base.get_world_counter()
    retired_methods=Any[]
    for migration in helper_migrations
        helper=getfield(JuBat,migration.name)
        types=Core.eval(JuBat,migration.types)
        old=which(helper,types)
        expected=Tuple{typeof(helper),types.parameters...}
        old.sig==expected && old.primary_world<=base_world &&
            normpath(String(old.file))==normpath(joinpath(bridge,"src/CzmSolve.jl")) ||
            error("Unexpected frozen helper method: $(migration.name)")
        retiring=Method[old]
        if migration.keyword
            keyword_types=Tuple{NamedTuple{(:bc_dofs,),Tuple{Nothing}},typeof(helper),types.parameters...}
            keyword_method=which(Core.kwcall,keyword_types)
            keyword_expected=Tuple{typeof(Core.kwcall),NamedTuple,typeof(helper),types.parameters...}
            keyword_method.sig==keyword_expected && keyword_method.primary_world<=base_world &&
                normpath(String(keyword_method.file))==normpath(joinpath(bridge,"src/CzmSolve.jl")) ||
                error("Unexpected frozen helper keyword method: $(migration.name)")
            pushfirst!(retiring,keyword_method)
        end
        for method in retiring
            push!(retired_methods,Dict("name"=>string(migration.name),"signature"=>string(method.sig),
                "file"=>String(method.file),"line"=>method.line,"primary_world"=>Int(method.primary_world)))
            Base.delete_method(method)
        end
    end
    for relative in candidate_paths
        remaining=copy(skipped[relative])
        remaining_includes=relative=="src/CzmSolve.jl" ? copy(expected_includes) : Expr[]
        Base.include(JuBat,joinpath(root,relative)) do statement
            if statement isa Expr && statement.head==:call && statement.args[1]==:include
                relative=="src/CzmSolve.jl" && !isempty(remaining_includes) &&
                    statement==first(remaining_includes) || error("Unchecked include during candidate load")
                popfirst!(remaining_includes)
                return nothing
            end
            declaration=arc_bridge_unwrap(statement)
            if declaration isa Expr && declaration.head in (:struct,:const)
                ast=repr(arc_bridge_ast(statement))
                position=findfirst(==(ast),remaining)
                position===nothing && error("Unchecked declaration during candidate load")
                deleteat!(remaining,position)
                return nothing
            end
            return statement
        end
        isempty(remaining) || error("Candidate loader missed checked declarations")
        isempty(remaining_includes) || error("Candidate loader missed checked includes")
    end
    method_receipt=Dict{String,Any}()
    for name in (:solve_czm_step,:_solve_czm_step_impl,:solve_czm_arc_length_step,
            :solve_czm_basic_step,:solve_czm_arc_target_step,:arc_equilibrium_trial,
            :arc_event_fractions,:cylindrical_arc_split_path,
            :assemble_coupled_system,:assemble_czm_system,
            :bilinear_traction_state,:bilinear_damage_gradient,:_bilinear_tangent,
            :bilinear_envelope_damage,:arc_gp_history_boundary,
            :arc_same_point,:arc_component_resolved,:arc_state_resolution)
        active=collect(methods(getfield(JuBat,name)))
        all(m->m.primary_world>base_world &&
            normpath(String(m.file)) in normpath.(joinpath.(root,candidate_paths)),active) ||
            error("Critical method is not a fresh candidate definition: $name")
        method_receipt[string(name)]=[Dict("signature"=>string(m.sig),
            "file"=>String(m.file),"line"=>m.line,"primary_world"=>Int(m.primary_world)) for m in active]
    end
    for name in (:cylindrical_arc_predictor,:cylindrical_arc_bordered_predictor,:cylindrical_arc_correction)
        active=collect(methods(getfield(JuBat,name)))
        length(active)==1 && all(m->m.primary_world>base_world &&
            normpath(String(m.file))==normpath(joinpath(root,"src/CzmSolveArcLength.jl")),active) ||
            error("Migrated helper is not one fresh candidate method: $name")
        method_receipt[string(name)]=[Dict("signature"=>string(m.sig),"file"=>String(m.file),
            "line"=>m.line,"primary_world"=>Int(m.primary_world)) for m in active]
    end
    isempty(methods(JuBat.ndof_bc_row)) || error("Removed frozen ndof_bc_row method remains active")
    arc_frozen_bytes(snapshot)==snapshot_before || error("Candidate loading mutated frozen input")
    open(joinpath(out,"g1_bridge_receipt.toml"),"w") do io
        TOML.print(io,Dict("base_head"=>base,"base_archive_sha256"=>bytes2hex(sha256(read(archive))),
            "base_export"=>bridge,"base_sources"=>base_sources,
            "candidate_sources"=>Dict(p=>bytes2hex(sha256(read(joinpath(root,p)))) for p in candidate_paths),
            "solver_include_order"=>collect(solver_parts),
            "retired_frozen_helper_methods"=>retired_methods,
            "skipped_identical_declarations"=>skipped,"positional_method_audit"=>signature_audit,
            "base_world"=>Int(base_world),"candidate_world"=>Int(Base.get_world_counter()),
            "critical_methods"=>method_receipt,"snapshot_unchanged_after_load"=>true,
            "entry_dispatch"=>"Base.invokelatest(run_frozen_arc_checks, ...)"))
    end
    return snapshot
end
