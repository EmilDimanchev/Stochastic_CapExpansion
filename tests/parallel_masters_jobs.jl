# Jobs for parallel_masters_tests.jl, included on the main process and on the master processes

# context: what each job needs to solve and to send its result back
cost_solve_context(MP, pool, SPs, inputs, settings, results) = (MP = MP, pool = pool, SPs = SPs, inputs = inputs, settings = settings, results = results)

# Solves inv + w·E[θ] + (1 - w)·CVaR[θ] and sends back (w, master output, process, waits for the workers)
function cost_solve_job!(c, w)
    set_objective_bendersMP!(c.MP, "System_Weighted_CVaR", c.inputs, c.settings; obj_weight = w)
    waits = Float64[]
    out = benders_algorithm(c.inputs, c.settings, c.MP, c.SPs, "Test_$w"; cut_pool = c.pool, mga_vector = round(Int, 10w))
    c.SPs.turn === nothing || push!(waits, turn_wait(c.SPs))
    put!(c.results, (w = w, gap = out["Gaps"][end], cost = out["MP"]["Inv_cost"] + w*out["Expected Value"] + (1 - w)*out["CVaR"], pid = myid(), waits = waits))
end

# "solve": rounds of subproblems. "error": throws. "die": ends the process in the middle of its turn.
function failing_job!(c, kind)
    x, x_line = 1000.0 .* ones(length(c.inputs["Resources"])), zeros(c.inputs["Number of lines"])
    kind == "error" && error("this job fails on purpose")
    if kind == "die"
        take!(c.SPs.turn.token)
        exit(1)
    end
    for _ in 1:1000     # far longer than the test should take, unless the other job's failure stops it
        run_all_subproblems(c.SPs, c.inputs, c.settings, x, x_line; minimal_payload = true)
    end
end

# For update_masters!: says which process ran it
report_context!(c, tag) = put!(c.results, (tag = tag, pid = myid()))
