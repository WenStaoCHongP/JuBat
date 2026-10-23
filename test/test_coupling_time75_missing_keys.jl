using Test
include(joinpath(@__DIR__,"..","tools","validate_case_batch_c_trace.jl"))

numbers75_missing(a)=(y=copy(a.y),mech=mech_numbers(a.mech),t_global=a.t_global)

@testset "75 required cutoff diagnostics fail before candidate publication" begin
    for key in ("thermal2D Vsolve status","thermal2D n_active_elements","cell current")
        for remove_key in (false,true)
            c=fixture_c("gp");c.opt.czm.update_interval=100
            rt=Dict{String,Any}();shots=JuBat.CZMSnapshot[]
            step=Ref{Any}();prior=Ref{Any}();prior_numbers=Ref{Any}()
            history=Ref{Any}();history_numbers=Ref{Any}();history_aliases=Ref{Any}()
            injected=Ref(false);mechanical_calls=Ref(0)
            failure_frames=Ref{Any}(nothing)
            observer=ev->begin
                if ev.kind==:init_BE
                    # Capture the actual production dictionary without changing
                    # initialization. Inject only after its initial publication.
                    step[]=ev.step_variables
                elseif ev.kind==:attempt_begin && !injected[]
                    prior[]=rt["accepted"];prior_numbers[]=numbers75_missing(prior[])
                    history[]=rt["history"];history_numbers[]=deepcopy(history[])
                    history_aliases[]=copy(history[])
                    # Diagnostic fault conditions make the two nested consumers
                    # reachable. These are not a fabricated physical-field test.
                    if key!="thermal2D Vsolve status"
                        step[]["thermal2D n_cutoff_elements"]=1.0
                        step[]["thermal2D cutoff_elements"]=[1.0]
                        step[]["thermal2D cutoff_ocv"]=[c.param.cell.v_h]
                        step[]["thermal2D n_active_elements"]=key=="cell current" ? 0.0 : 1.0
                    end
                    remove_key && delete!(step[],key)
                    injected[]=true
                end
            end
            JuBat.mechanical_step_observer[]=ev->(ev.phase==:before && (mechanical_calls[]+=1))
            result=Ref{Any}()
            failure=try
                result[]=JuBat.Solve(c;variables=rt,return_final_state=true,
                    czm_snapshots=shots,chemical_step_observer=observer)
                nothing
            catch err
                failure_frames[]=stacktrace(catch_backtrace())
                err
            finally
                JuBat.mechanical_step_observer[]=nothing
            end
            @test injected[]
            if remove_key
                @test failure isa KeyError && failure.key==key
                # A later history lookup of the same missing key must not
                # masquerade as fail-fast at its diagnostic consumer.
                @test failure_frames[]!==nothing && !any(frame->occursin("Variable_update!",string(frame.func)),failure_frames[])
                @test rt["accepted"]===prior[]
                @test numbers75_missing(rt["accepted"])==prior_numbers[]
                @test rt["history"]===history[] && isequal(rt["history"],history_numbers[])
                @test all(rt["history"][k]===history_aliases[][k] for k in keys(history_aliases[]))
                @test isempty(shots) && mechanical_calls[]==0
            else
                @test failure===nothing
                expected_reason=key=="cell current" ? "voltage_cutoff_low" : "time_limit"
                expected_time=key=="cell current" ? 36e-6 : 0.03
                @test result[]["termination_reason"]==expected_reason
                @test isapprox(result[]["final_state"].t_global,expected_time;atol=1e-15,rtol=0)
                @test length(shots)==mechanical_calls[]==1
            end
        end
    end
end
