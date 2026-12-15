function write_result_csv(run, case::JuBat.Case, directory::AbstractString; charge=false)
    return JuBat.with_tab_results_csv(run, case, directory; charge)
end
