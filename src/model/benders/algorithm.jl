# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Stochastic equilibrium model algorithm
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


export benders_algorithm

function _memory_debug_enabled(settings::Dict)
    return get(settings, "Memory debug flag", false)
end

function _log_iteration_memory!(settings::Dict, label::String, iteration::Int, MP::Model, payloads::AbstractVector)
    if !_memory_debug_enabled(settings)
        return nothing
    end

    payload_report = join([
        "$(name)=$(round(Base.summarysize(obj) / 1024^2; digits=2)) MiB"
        for (name, obj) in payloads
    ], ", ")

    n_cuts = count(
        con -> startswith(name(con), "optimality_cut_"),
        all_constraints(MP, include_variable_in_set_constraints = false),
    )
    free_mem_mb = round(Sys.free_memory() / 1024^2; digits = 2)

    @info("[$(label) iter $(iteration)] $(payload_report), MP_cuts=$(n_cuts), system_free=$(free_mem_mb) MiB")
    return nothing
end

function _warmstart_debug_enabled(settings::Dict)
    return get(settings, "Warmstart debug flag", false)
end

# Logs solver-work counters (not just wall-clock, which is noisy) right after an
# optimize! call, so warmstart effectiveness can be verified directly: a shrinking or
# flat per-iteration simplex-iteration count as cuts accumulate is a much stronger signal
# that a warm-started re-solve is actually reusing the previous basis than a timing
# comparison is. Off by default (see _warmstart_debug_enabled) so it costs nothing on
# production runs.
function _log_solver_work!(label::String, model::Model, settings::Dict)
    if !_warmstart_debug_enabled(settings)
        return nothing
    end
    simplex_iters = try
        MOI.get(model, MOI.SimplexIterations())
    catch
        missing
    end
    barrier_iters = try
        MOI.get(model, MOI.BarrierIterations())
    catch
        missing
    end
    @info("[warmstart $(label)] simplex_iters=$(simplex_iters), barrier_iters=$(barrier_iters)")
    return nothing
end

# "Max iterations" caps each Benders solve; one that hasn't converged by then errors.
# Defaults to 150 for settings files written before the key existed.
function max_benders_iterations(settings::AbstractDict)
    J_max = get(settings, "Max iterations", 150)
    (J_max isa Integer && J_max >= 1) || error("\"Max iterations\" must be a positive integer, got $(repr(J_max)).")
    return J_max
end

# The risk weight w that LB and UB use: the one the master's objective was set with
# (objective_risk_weight). A caller may still pass risk_aversion_weight, but it has to agree.
function bound_risk_weight(MP::Model, risk_aversion_weight)
    w = objective_risk_weight(MP)
    w === nothing && error("benders_algorithm: the master's objective isn't a cost objective; set it with set_objective_bendersMP! first.")
    if risk_aversion_weight !== nothing && !isapprox(risk_aversion_weight, w; atol = 1e-9)
        error("benders_algorithm: risk_aversion_weight = $(risk_aversion_weight), but the master's objective uses weight $(w).")
    end
    return w
end

# SPs (and Eval_SPs) are SubproblemSets; not annotated because worker_functions.jl is included after this file
# risk_aversion_weight defaults to the weight of the master's objective (bound_risk_weight).
function benders_algorithm(inputs::Dict, settings::Dict, MP::Model, SPs, case_name::String; Eval_SPs = nothing, mapping = false, risk_aversion_weight = nothing, cut_pool = CutPool(settings), solve_type::String = "Anchor", mga_vector::Int = 0)
    J_max = max_benders_iterations(settings)
    risk_aversion_weight = bound_risk_weight(MP, risk_aversion_weight)
    solve_start = time()

    # Initialize
    settings["Search equilibria"] = false
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]
    G = inputs["Number of generation resources"]    
    O =  inputs["Number of storage resources"]
    R = G + O
    T = inputs["Number of periods"]
    L = inputs["Number of lines"]

    conv_tol = settings["Convergence tolerance"]
    capacity_mix = []
    line_expansion = []
    results = Dict{String, Any}()
    output_mp = Dict{String, Any}()
    output_mp_unst = Dict{String, Any}()

    if Eval_SPs !== nothing
        log_detail("Evaluation SPs provided. Will use these to catalogue performance in addition to base SPs.")
        (S_eval, F_eval, K_eval) = scenario_dims(Eval_SPs)
        P_eval = inputs["Full Demand scenario probabilities"]
        P_f_eval = inputs["Full Gas price scenario probabilities"]
        P_k_eval = inputs["Full Weather scenario probabilities"]
    end



    # Initializing new bound settings
    LB_hist = [-Inf]
    UB_hist = [Inf]
    inv_cost_hist = []
    time_mp_hist = []
    time_sp_hist = []
    time_reg_hist = []
    
    UB = Inf
    P = inputs["Demand scenario probabilities"]
    P_f = inputs["Gas price scenario probabilities"]
    P_k = inputs["Weather scenario probabilities"]
    VaR_Percent = settings["Value-at-Risk percent"] 
    # Bounds include CVaR whenever the master's objective does, whatever "Risk aversion flag" says
    risk_aversion_flag = risk_aversion_weight < 1
    expected_value = 0.0
    cvar_estimate = 0.0
    min_UB = Inf
    unst_LB = -Inf
    inv_cost_unst = 0.0
    # Stagnation fallback: if the LB hasn't moved for `lb_stall_limit` iterations, regularization is
    # turned off for the rest of this solve (see the regularization branch).
    mp_settings = master_settings(settings)
    regularization_flag = mp_settings["Regularization flag"]
    regularization_strategy = mp_settings["Regularization strategy"]
    lb_stall_limit = mp_settings["LB stall limit"]
    lb_stall_tol = mp_settings["LB stall tolerance"]
    lb_stall_count = 0
    prune_window_j = prune_window(cut_pool, solve_type)
    gamma = 0.25 # Initial regularization parameter; will be adjusted based on gap. Starts
                 # loose (few/unreliable cuts early on) and adjust_gamma tightens it down
                 # to a floor of 0.05 as iterations prove the cut model trustworthy.
    phi = 0.5
    if regularization_strategy == "QTR"
        gamma = 0.5
    end

    gaps = []
    all_outputs_sp = Vector{Any}(undef, J_max)
    cvars = Vector{Any}(undef, J_max)
    evs = Vector{Any}(undef, J_max)
    all_outputs_mp = Vector{Any}(undef, J_max)
    minimal_payload = true
    first_write = 1
    indicator_written = false
    sep_hist = []
    time_reg_iter = nothing # regularization solve time behind the current iterate (none for the first)

    if mapping 
        if risk_aversion_weight == 0.0
            mapping = false
        end
        log_detail("Mapping flag is true; will catalogue full iteration data for feasible space mapping")
        minimal_payload = false
    end

    live_cuts_at_start = seed!(cut_pool, MP, mga_vector)
    time_mp = time()
    output_mp, sep = separate!(cut_pool, MP, settings, risk_aversion_weight)
    time_mp = time() - time_mp
    push!(sep_hist, sep)
    alpha_ev = output_mp["Expected alpha"]/settings["Scaling factor cost"]

    if risk_aversion_flag
        u_cvar = output_mp["CVaR term"]/settings["Scaling factor cost"]
        risk_adjusted_LB = risk_aversion_weight*alpha_ev + (1-risk_aversion_weight)*u_cvar
        LB = risk_adjusted_LB + output_mp["Inv_cost"]/settings["Scaling factor cost"]
    else
        LB = alpha_ev + output_mp["Inv_cost"]/settings["Scaling factor cost"]
    end
    capacity_mix_initial = output_mp["Capacity"]
    line_expansion_initial = output_mp["Line expansion"]
    push!(capacity_mix, capacity_mix_initial)
    push!(line_expansion, line_expansion_initial)
    stab_cent_cap = capacity_mix_initial
    stab_cent_line = line_expansion_initial
    push!(inv_cost_hist, output_mp["Inv_cost"]/settings["Scaling factor cost"])
    push!(time_mp_hist, time_mp)


    # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Algorithm
    # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    algorithm_start_time = time()

    for j in 1:J_max
        log_detail("*** Iteration: $j")

        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Subproblems
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 

        log_detail("Running economic dispatch sub-problems")
        sp_obj_per_iter = zeros(S, F, K)
        sp_all_results = Array{Any}(undef, S, F, K)


        #set_capacity_parameters!(SPs, capacity_mix[j], line_expansion[j])

    
        time_sp = time()
        outputs_sp = run_all_subproblems(SPs, inputs, settings, capacity_mix[j], line_expansion[j], minimal_payload=minimal_payload)
        time_sp = time() - time_sp
        push!(time_sp_hist, time_sp)

        sp_all_results = outputs_sp

        sp_obj_per_iter = reshape([outputs_sp[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K))
        
        # One cut per subproblem (scenario × time block); sp_obj_per_iter stays per scenario for the UB
        cut_terms = block_cut_terms(outputs_sp)
        _log_iteration_memory!(settings, "benders-subproblem", j, MP, [
            "outputs_sp" => outputs_sp,
            "sp_obj_per_iter" => sp_obj_per_iter,
            "cut_terms" => cut_terms,
        ])
        expected_value = sum(P[s]*P_f[f]*P_k[k]*sp_obj_per_iter[s,f,k] for s in 1:S, f in 1:F, k in 1:K)/settings["Scaling factor cost"] 
        cvar_estimate = 0.0
    
        if all(scenario_dims(SPs) .>= (1,1,1))
            cvar_estimate = compute_cvar(sp_obj_per_iter, P, P_f, P_k, VaR_Percent)/settings["Scaling factor cost"]
        end
        

        if risk_aversion_flag
            UB = risk_aversion_weight*expected_value + (1-risk_aversion_weight)*cvar_estimate + output_mp["Inv_cost"]/settings["Scaling factor cost"]
        else    
            UB = expected_value + output_mp["Inv_cost"]/settings["Scaling factor cost"]
        end
        if UB < min_UB
            min_UB = UB
            stab_cent_cap = capacity_mix[j]
            stab_cent_line = line_expansion[j]
        end
        push!(UB_hist, min_UB)
        
        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Convergence check
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        # UB
        #ub_estimate = SP_obj[j]./settings["Scaling factor cost"]
        #push!(upper_bounds, ub_estimate)
        
        #gaps = (upper_bounds[j].-lower_bounds[j])./lower_bounds[j]  
        
        #if any(1e-6 .< gaps .< 0)
        #    @warn("Negative gap detected; check model formulation.")
        #end

            
        #@info("Maximum percentage gap: $(maximum(abs.(gaps)) * 100)%")

        gap = (min_UB - LB)/abs(LB)
        push!(gaps, gap)
        log_detail("Gap: $(gap * 100)%")
        log_detail("LB: $(round(LB; digits=2)), UB: $(round(min_UB; digits=2)), Time MP: $(round(time_mp; digits=2)) seconds, Time SP: $(round(time_sp; digits=2)) seconds")
        @info(iter_line(case_name, j; gap = gap, LB = LB, UB = min_UB, time_mp = time_mp, time_sp = time_sp, sep = sep_hist[end],
                        live = length(cut_pool.live), time_reg = time_reg_iter))
        if gap < 0 && abs(gap) > 1e-6
            error("Negative gap detected; check model formulation.")
        end


        #if maximum(abs.(gaps)) <= conv_tol
        if gap <= conv_tol    
            log_detail("Convergence achieved with maximum percentage gap of $((gap) * 100)%")
            final_start = time()
            output_mp = run_planning_model(MP, settings, risk_aversion_weight)
            #set_capacity_parameters!(SPs, output_mp["Capacity"])
            sp_all_results = run_all_subproblems(SPs, inputs, settings, output_mp["Capacity"], output_mp["Line expansion"]; minimal_payload=false)
            all_outputs_mp[j] = output_mp
            all_outputs_sp[j] = sp_all_results
            evs[j] = sum(P[s]*P_f[f]*P_k[k]*sp_all_results[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K)
            cvars[j] = compute_cvar(reshape([sp_all_results[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K)), P, P_f, P_k, VaR_Percent)
            push!(time_reg_hist, 0.0)
            results["MP"] = output_mp
            results["SPs"] = sp_all_results
            results["CVaR"] = cvar_estimate*settings["Scaling factor cost"]
            results["Expected Value"] = expected_value*settings["Scaling factor cost"]
            results["Capacity per iteration"] = [round.(row; digits=2) for row in capacity_mix]
            #results["Upper bounds"] = upper_bounds
            #results["Lower bounds"] = lower_bounds
            results["LB_hist"] = LB_hist
            results["UB_hist"] = UB_hist
            results["Time MP hist"] = time_mp_hist
            results["Time SP hist"] = time_sp_hist
            results["Time Reg hist"] = time_reg_hist
            results["Gaps"] = gaps
            if mapping
                results["CVaR_hist"] = cvars[first_write:j]
                results["Expected Value hist"] = evs[first_write:j]
                results["All SP outputs per iteration"] = all_outputs_sp[first_write:j]
                results["All MP outputs per iteration"] = all_outputs_mp[first_write:j]
                results["first_write"] = first_write 
            end
            results["Sep hist"] = sep_hist
            results["Live cuts at start"] = live_cuts_at_start

            # Evaluate MP sol on Eval SPs if needed
            if Eval_SPs !== nothing
                log_detail("Evaluating current MP solution on evaluation SPs to track performance on these scenarios.")
                outputs_sp_eval = run_all_subproblems(Eval_SPs, inputs, settings, output_mp["Capacity"], output_mp["Line expansion"]; minimal_payload=false)
                results["SPs_eval"] = outputs_sp_eval
                results["CVaR_Eval"] = compute_cvar(reshape([outputs_sp_eval[s,f,k]["SP objective"] for s in 1:S_eval, f in 1:F_eval, k in 1:K_eval], (S_eval, F_eval, K_eval)), P_eval, P_f_eval, P_k_eval, VaR_Percent)
                results["Expected Value Eval"] = sum(P_eval[s]*P_f_eval[f]*P_k_eval[k]*outputs_sp_eval[s,f,k]["SP objective"] for s in 1:S_eval, f in 1:F_eval, k in 1:K_eval)
            
            end
            results["Time final"] = time() - final_start

            break
        else
            if mapping && gap <= settings["Mapping settings"]["Mapping gap threshold"]
                all_outputs_sp[j] = outputs_sp
                cvars[j] = cvar_estimate*settings["Scaling factor cost"]
                evs[j] = expected_value*settings["Scaling factor cost"]
                all_outputs_mp[j] = output_mp

                if indicator_written == false
                    indicator_written = true
                    first_write = j
                    regularization_flag = false
                end
            end

            add_cuts!(cut_pool, add_optimality_cuts!(MP, cut_terms.objective, cut_terms.capacity_dual, cut_terms.line_dual, capacity_mix[j], line_expansion[j], cut_terms.coeff, inputs, settings, j, case_name))
            log_detail("Running investment problem")
            time_mp = time()
            output_mp_unst, sep = separate!(cut_pool, MP, settings, risk_aversion_weight)
            time_mp = time() - time_mp
            push!(time_mp_hist, time_mp)
            push!(sep_hist, sep)
            alpha_ev = output_mp_unst["Expected alpha"]/settings["Scaling factor cost"]
            if risk_aversion_flag
                u_cvar = output_mp_unst["CVaR term"]/settings["Scaling factor cost"]
                risk_adjusted_LB = risk_aversion_weight*alpha_ev + (1-risk_aversion_weight)*u_cvar
                LB_unst = risk_adjusted_LB + output_mp_unst["Inv_cost"]/settings["Scaling factor cost"]
            else
                LB_unst  = alpha_ev + output_mp_unst["Inv_cost"]/settings["Scaling factor cost"]
            end
            inv_cost_unst = output_mp_unst["Inv_cost"]/settings["Scaling factor cost"]
            LB_prev = LB
            LB = max(LB, LB_unst)
            lb_stall_count = (LB - LB_prev) <= lb_stall_tol*abs(LB) ? lb_stall_count + 1 : 0
            push!(LB_hist, LB)

            time_reg_iter = nothing # regularization time behind the next iterate, for its ITER| line
            skip_reg_for_stall = lb_stall_count >= lb_stall_limit
            if skip_reg_for_stall && regularization_flag
                @info("LB has not improved for $lb_stall_count iterations; turning off regularization for remainder of iterations for this problem.")
                regularization_flag = false
            end
            regularize = regularization_flag && (gap * 100) > 1 # do not run regularization when gap is tight -> takes extra time and can have numerical issues

            # Before prune! deletes rows: Gurobi drops the basis once the model changes. The level-set
            # solve leaves none, so the next master solve starts from this one (see save_master_basis!).
            if regularize && regularization_strategy == "Level Set"
                save_master_basis!(MP, settings)
            end
            # Before regularization, so MP still holds the unstabilized solve's duals
            prune!(cut_pool, MP, j, prune_window_j)

            if regularize
                if regularization_strategy == "Level Set"
                    #gamma = adjust_gamma(UB_hist[end-1], min_UB, LB, gamma)
                    log_detail("Applying level set regularization to master problem") #(gamma=$(round(gamma; digits=3)))")
                    time_reg = time()
                    output_mp = level_set_regularization(MP, min_UB, LB, gamma, settings)
                    time_reg = time() - time_reg
                    time_reg_iter = time_reg
                    log_detail("Regularization solve time: $(round(time_reg; digits=2)) seconds")
                    if output_mp === nothing
                        # Level-set solve hit a (numerical, not logical - see the warning
                        # logged inside level_set_regularization) infeasibility. Rather than
                        # crash the whole run over one bad iteration, keep the unstabilized
                        # solution we already have and move on; the next iteration's cuts
                        # will likely shift the level enough for it to solve cleanly again.
                        output_mp = output_mp_unst
                    else
                        alpha_ev_stb = output_mp["Expected alpha"]/settings["Scaling factor cost"]
                        if risk_aversion_flag
                            u_cvar_stb = output_mp["CVaR term"]/settings["Scaling factor cost"]
                            risk_adjusted_LB_stb = risk_aversion_weight*alpha_ev_stb + (1-risk_aversion_weight)*u_cvar_stb
                            #LB = risk_adjusted_LB_stb + output_mp["Inv_cost"]/settings["Scaling factor cost"]
                        else
                            #LB = alpha_ev_stb + output_mp["Inv_cost"]/settings["Scaling factor cost"]
                        end
                        #@info("Pre-reg LB: $LB_unst, Post-reg LB: $LB")
                    end
                    push!(time_reg_hist, time_reg)
                elseif regularization_strategy == "QTR"
                    x_vector = vcat(vec(output_mp_unst["Capacity"]), vec(output_mp_unst["Line expansion"]))
                    gamma, phi = set_gamma_qtr(gamma, phi, inv_cost_unst, inv_cost_hist[end], x_vector)
                    output_mp = qtr_regularization(MP, stab_cent_cap, stab_cent_line, gamma, settings)
                    alpha_ev_stb = output_mp["Expected alpha"]/settings["Scaling factor cost"]
                    if risk_aversion_flag
                        u_cvar_stb = output_mp["CVaR term"]/settings["Scaling factor cost"]
                        risk_adjusted_LB_stb = risk_aversion_weight*alpha_ev_stb + (1-risk_aversion_weight)*u_cvar_stb
                        #LB = risk_adjusted_LB_stb + output_mp["Inv_cost"]/settings["Scaling factor cost"]
                    else
                        #LB = alpha_ev_stb + output_mp["Inv_cost"]/settings["Scaling factor cost"]
                    end
                    #@info("Pre-reg LB: $LB_unst, Post-reg LB: $LB")
                    push!(inv_cost_hist, output_mp["Inv_cost"]/settings["Scaling factor cost"])
                end
            else
                output_mp = output_mp_unst
                push!(time_reg_hist, 0.0)
            end

            # Update MP solution outputs
            push!(capacity_mix, output_mp["Capacity"])
            push!(line_expansion, output_mp["Line expansion"])
            log_detail("New capacity mix: $(round.(output_mp["Capacity"]; digits=2)), Line expansion: $(round.(output_mp["Line expansion"]; digits=2))")
            _log_iteration_memory!(settings, "benders-master", j, MP, [
                "capacity_mix" => capacity_mix,
                "line_expansion" => line_expansion,
                "LB_hist" => LB_hist,
                "UB_hist" => UB_hist,
            ])
        end
    end
    elapsed = time() - algorithm_start_time
    log_detail("Total elapsed time for algorithm: $(elapsed) seconds")

    if isempty(results)
        # Never hit the convergence branch, so `results` was never populated. Fail loudly
        # and specifically here rather than let the caller crash on a confusing
        # KeyError several frames away when it reads e.g. output["Gaps"].
        error("Benders algorithm for case \"$(case_name)\" did not converge within $(J_max) iterations (final gap: $(round(gaps[end]*100; digits=4))%, target: $(round(conv_tol*100; digits=4))%).")
    end

    # Report results
    results["Elapsed"] = time() - solve_start # whole solve, including the first MP solve (unlike `elapsed`)
    log_detail("Final capacity mix:" * string(results["Capacity per iteration"]))
    return results

end

function compute_cvar(SP_obj, P, P_f, P_k, VaR_Percent)
    alpha = VaR_Percent
    if !(0.0 < alpha <= 1.0)
        throw(ArgumentError("VaR_Percent must be in (0, 1]. Got $(alpha)."))
    end

    # Flatten SP_obj and associated probabilities
    sp_obj_flat = vec(SP_obj)
    prob_flat = vec([
        P[s] * P_f[f] * P_k[k]
        for s in 1:size(SP_obj, 1), f in 1:size(SP_obj, 2), k in 1:size(SP_obj, 3)
    ])

    if length(sp_obj_flat) != length(prob_flat)
        throw(ArgumentError("SP_obj and probability vectors have inconsistent sizes."))
    end

    total_prob = sum(prob_flat)
    if total_prob <= 0.0
        throw(ArgumentError("Total probability mass must be positive."))
    end

    # Normalize probabilities to avoid floating-point drift from 1.0.
    prob_flat = prob_flat ./ total_prob

    # The tail rule itself lives in _cvar_tail_weights_sorted so GridFill
    # (src/model/sampling) uses exactly the same tail set; the sum below is taken
    # in the same (descending) order as before, so results are bit-for-bit unchanged.
    sorted_indices, tail_weights = _cvar_tail_weights_sorted(sp_obj_flat, prob_flat, alpha)
    sp_obj_sorted = sp_obj_flat[sorted_indices]

    tail_weighted_sum = 0.0
    last_in_tail = something(findlast(!iszero, tail_weights), 0)
    for i in 1:last_in_tail
        tail_weighted_sum += sp_obj_sorted[i] * tail_weights[i]
    end

    return tail_weighted_sum / alpha
end

# Tail weights behind compute_cvar: sort outcomes descending and take probability mass
# greedily until alpha is used up (the boundary scenario gets a fractional weight).
# Returns the sort order and the weight of each sorted outcome (zeros after the tail);
# the weights sum to alpha. `prob_flat` must already be normalized.
function _cvar_tail_weights_sorted(sp_obj_flat::AbstractVector, prob_flat::AbstractVector, alpha::Real)
    sorted_indices = sortperm(sp_obj_flat; rev = true)
    prob_sorted = prob_flat[sorted_indices]
    weights = zeros(length(sp_obj_flat))

    remaining_tail_mass = alpha
    for i in eachindex(prob_sorted)
        if remaining_tail_mass <= 1e-14
            break
        end
        weights[i] = min(prob_sorted[i], remaining_tail_mass)
        remaining_tail_mass -= weights[i]
    end
    return sorted_indices, weights
end

# Same tail weights, but returned in the ORIGINAL scenario order, so that
# dot(w, θ) / alpha == compute_cvar(θ, ...) and dot(w, g) / alpha is the CVaR subgradient.
function cvar_tail_weights(θ::AbstractVector, p::AbstractVector, alpha::Real)
    p_norm = p ./ sum(p)
    sorted_indices, weights_sorted = _cvar_tail_weights_sorted(θ, p_norm, alpha)
    weights = zeros(length(θ))
    weights[sorted_indices] = weights_sorted
    return weights
end

# solve_type is "Budget", "EV cap" or "CVaR cap" (the keys of Cut settings' "Prune window").
# SPs (and Eval_SPs) are SubproblemSets; not annotated because worker_functions.jl is included after this file
function mga_benders(inputs::Dict, settings::Dict, MP::Model, SPs, budgets::Dict, case_name::String; Eval_SPs = nothing, mapping = false, cut_pool = CutPool(settings), solve_type::String = "Budget", mga_vector::Int = 0)
    J_max = max_benders_iterations(settings)
    solve_start = time()

    # Initialize
    settings["Search equilibria"] = false
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]
    G = inputs["Number of generation resources"]    
    O =  inputs["Number of storage resources"]
    R = G + O
    T = inputs["Number of periods"]
    L = inputs["Number of lines"]

    if Eval_SPs !== nothing
        log_detail("Evaluation SPs provided. Will use these to catalogue performance in addition to base SPs.")
        (S_eval, F_eval, K_eval) = scenario_dims(Eval_SPs)
        P_eval = inputs["Full Demand scenario probabilities"]
        P_f_eval = inputs["Full Gas price scenario probabilities"]
        P_k_eval = inputs["Full Weather scenario probabilities"]
    end


    conv_tol = settings["Convergence tolerance"]
    capacity_mix = []
    line_expansion = []
    results = Dict{String, Any}()
    output_mp = Dict{String, Any}()
    output_mp_unst = Dict{String, Any}()


    # Initializing new bound settings
    LB_hist = []
    UB_hist = []
    time_MP_hist = []
    time_SP_hist = []


    budget_types = collect(keys(budgets))
    UBs = [Inf for _ in budget_types]
    min_UBs = [Inf for _ in budget_types]
    gaps = [Inf for _ in budget_types]
    LBs = [0.0 for _ in budget_types]

    for (i, budget_entry) in enumerate(budget_types)
        if budget_entry == "Transformed"
            LBs[i] = budgets[budget_entry]["budget"]
        else
            LBs[i] = budgets[budget_entry]
        end
    end
    

    P = inputs["Demand scenario probabilities"]
    P_f = inputs["Gas price scenario probabilities"]
    P_k = inputs["Weather scenario probabilities"]
    VaR_Percent = settings["Value-at-Risk percent"] 
    risk_aversion_weight = settings["Risk aversion weight"]
    risk_aversion_flag = settings["Risk aversion flag"]
    expected_value = 0.0
    cvar_estimate = 0.0
    gap_hist = []
    all_outputs_sp = Vector{Any}(undef, J_max)
    cvars = Vector{Any}(undef, J_max)
    evs = Vector{Any}(undef, J_max)
    all_outputs_mp = Vector{Any}(undef, J_max)
    indicator_written = false
    first_write = 1
    prune_window_j = prune_window(cut_pool, solve_type)
    sep_hist = []

    if mapping
        log_detail("Mapping flag is true; will catalogue full iteration data for feasible space mapping")
    end

    live_cuts_at_start = seed!(cut_pool, MP, mga_vector)
    time_mp = time()
    output_mp, sep = separate!(cut_pool, MP, settings, risk_aversion_weight)
    time_mp = time() - time_mp
    push!(sep_hist, sep)
     
    capacity_mix_initial = output_mp["Capacity"]
    line_expansion_initial = output_mp["Line expansion"]
    push!(capacity_mix, capacity_mix_initial)
    push!(line_expansion, line_expansion_initial)
    push!(time_MP_hist, time_mp)
    
    minimal_payload = true
    if mapping
        minimal_payload = false
    end

    # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Algorithm
    # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    algorithm_start_time = time()

    for j in 1:J_max
        log_detail("*** Iteration: $j")

        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Subproblems
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 
        # Actual sps
        log_detail("Running economic dispatch sub-problems")
        sp_obj_per_iter = zeros(S, F, K)
        sp_all_results = Array{Any}(undef, S, F, K)


        #set_capacity_parameters!(SPs, capacity_mix[j])

    
        time_sp = time()
        outputs_sp = run_all_subproblems(SPs, inputs, settings, capacity_mix[j], line_expansion[j], minimal_payload=minimal_payload)
        time_sp = time() - time_sp
        push!(time_SP_hist, time_sp)

        sp_all_results = outputs_sp

        sp_obj_per_iter = reshape([outputs_sp[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K))
        
        # One cut per subproblem (scenario × time block); sp_obj_per_iter stays per scenario for the UB
        cut_terms = block_cut_terms(outputs_sp)
        _log_iteration_memory!(settings, "mga-subproblem", j, MP, [
            "outputs_sp" => outputs_sp,
            "sp_obj_per_iter" => sp_obj_per_iter,
            "cut_terms" => cut_terms,
        ])

        


        #=============

        Compute convergence metrics and update bounds

        ============#
        # Make UB cost estimates based on current SP solutions
        expected_value = sum(P[s]*P_f[f]*P_k[k]*sp_obj_per_iter[s,f,k] for s in 1:S, f in 1:F, k in 1:K)/settings["Scaling factor cost"] 
        cvar_estimate = 0.0
        if isnothing(Eval_SPs) || all(scenario_dims(SPs) .>= (1,1,1))
            cvar_estimate = compute_cvar(sp_obj_per_iter, P, P_f, P_k, VaR_Percent)/settings["Scaling factor cost"]
        end


        # Build actual UBs based on risk aversion settings and budget types ---- supports multiple budget types at once, but will track the minimum UB across iterations for each type separately
        for (i, budget_type) in enumerate(budget_types)
            if budget_type == "System_Expected"
                UBs[i] = expected_value + output_mp["Inv_cost"]/settings["Scaling factor cost"]
            elseif budget_type == "System_Weighted_CVaR"
                UBs[i] = risk_aversion_weight*expected_value + (1-risk_aversion_weight)*cvar_estimate + output_mp["Inv_cost"]/settings["Scaling factor cost"]
            elseif budget_type == "CVaR"
                UBs[i] = cvar_estimate
            elseif budget_type == "System_CVaR"
                UBs[i] = cvar_estimate + output_mp["Inv_cost"]/settings["Scaling factor cost"]
            elseif budget_type == "Expected"
                UBs[i] = expected_value
            elseif budget_type == "Transformed"
                UBs[i] = budgets["Transformed"]["transform_cvar"]*cvar_estimate + budgets["Transformed"]["transform_sys"]*(expected_value + output_mp["Inv_cost"]/settings["Scaling factor cost"])
                log_detail("Transformed UB: $(UBs[i]), CVaR: $(cvar_estimate), Expected: $(expected_value), Inv_cost: $(output_mp["Inv_cost"]/settings["Scaling factor cost"])")
            else
                error("Budget type $(budget_type) not recognized for UB calculation.")
            end

            if UBs[i] < min_UBs[i]
                min_UBs[i] = UBs[i]
            end
        end
        push!(UB_hist, min_UBs)

        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Convergence check
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        for (i, type) in enumerate(budget_types)
            gaps[i] = (min_UBs[i] - LBs[i])/abs(LBs[i])
            log_detail("Budget type: $(type), Gap: $(round(gaps[i], digits=4) * 100)%, LB: $(round(LBs[i], digits=6)), UB: $(round(min_UBs[i], digits=6)), Time MP: $(round(time_mp; digits=2)) seconds, Time SP: $(round(time_sp; digits=2)) seconds")
        end
        @info(iter_line(case_name, j; gap = [t => gaps[i] for (i, t) in enumerate(budget_types)], UB = [t => min_UBs[i] for (i, t) in enumerate(budget_types)],
                        time_mp = time_mp, time_sp = time_sp, sep = sep_hist[end], live = length(cut_pool.live)))
        push!(gap_hist, deepcopy(gaps))
        #if maximum(abs.(gaps)) <= conv_tol
        if isapprox(maximum(gaps), 0; atol = settings["Budget convergence tolerance"]) || all(gaps .<= conv_tol)    
            log_detail("Convergence achieved with maximum percentage gap of $((maximum(gaps)) * 100)%")
            final_start = time()

            output_mp = run_planning_model(MP, settings, risk_aversion_weight)
            #set_capacity_parameters!(SPs, output_mp["Capacity"], output_mp["Line expansion"])
            sp_all_results = run_all_subproblems(SPs, inputs, settings, output_mp["Capacity"], output_mp["Line expansion"]; minimal_payload=false)
            if mapping 
                all_outputs_mp[j] = output_mp
                all_outputs_sp[j] = sp_all_results
                evs[j] = sum(P[s]*P_f[f]*P_k[k]*sp_all_results[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K)
                cvars[j] = compute_cvar(reshape([sp_all_results[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K)), P, P_f, P_k, VaR_Percent)

                results["CVaR_hist"] = cvars[first_write:j]
                results["Expected Value hist"] = evs[first_write:j]
                results["All SP outputs per iteration"] = all_outputs_sp[first_write:j]
                results["All MP outputs per iteration"] = all_outputs_mp[first_write:j]
                results["first_write"] = first_write
            end
            results["Time MP hist"] = time_MP_hist
            results["Time SP hist"] = time_SP_hist
            results["MP"] = output_mp
            results["SPs"] = sp_all_results
            results["Expected Value"] = expected_value*settings["Scaling factor cost"]
            results["Capacity per iteration"] = [round.(row; digits=2) for row in capacity_mix]
            results["Line expansion per iteration"] = [round.(row; digits=2) for row in line_expansion]
            results["CVaR"] = cvar_estimate*settings["Scaling factor cost"]
            #results["Upper bounds"] = upper_bounds
            #results["Lower bounds"] = lower_bounds
            results["UB_hist"] = UB_hist
            results["Gaps"] = gap_hist
            results["Sep hist"] = sep_hist
            results["Live cuts at start"] = live_cuts_at_start

            log_detail("Gaps at convergence: $(gap_hist[end])")
            

            

            # Evaluate MP sol on Eval SPs if needed
            if Eval_SPs !== nothing
                log_detail("Evaluating current MP solution on evaluation SPs to track performance on these scenarios.")
                #set_capacity_parameters!(Eval_SPs, output_mp["Capacity"], output_mp["Line expansion"])
                outputs_sp_eval = run_all_subproblems(Eval_SPs, inputs, settings, output_mp["Capacity"], output_mp["Line expansion"]; minimal_payload=false)
                results["SPs_eval"] = outputs_sp_eval
                results["CVaR_Eval"] = compute_cvar(reshape([outputs_sp_eval[s,f,k]["SP objective"] for s in 1:S_eval, f in 1:F_eval, k in 1:K_eval], (S_eval, F_eval, K_eval)), P_eval, P_f_eval, P_k_eval, VaR_Percent)
                results["Expected Value Eval"] = sum(P_eval[s]*P_f_eval[f]*P_k_eval[k]*outputs_sp_eval[s,f,k]["SP objective"] for s in 1:S_eval, f in 1:F_eval, k in 1:K_eval)
            end
            results["Time final"] = time() - final_start
            break
        else
            if mapping && maximum(gaps) <= settings["Mapping settings"]["Mapping gap threshold"]
                all_outputs_sp[j] = outputs_sp
                cvars[j] = cvar_estimate*settings["Scaling factor cost"]
                evs[j] = expected_value*settings["Scaling factor cost"]
                all_outputs_mp[j] = output_mp

                if indicator_written == false
                    #@info("Gap $(maximum(gaps)*100)% is within mapping threshold; will save iteration data and turn off regularization for feasible space mapping starting next iteration.")
                    indicator_written = true
                    first_write = j
                end
            end

            add_cuts!(cut_pool, add_optimality_cuts!(MP, cut_terms.objective, cut_terms.capacity_dual, cut_terms.line_dual, capacity_mix[j], line_expansion[j], cut_terms.coeff, inputs, settings, j, case_name))
            log_detail("Running investment problem")
            time_mp = time()
            output_mp, sep = separate!(cut_pool, MP, settings, risk_aversion_weight)
            time_mp = time() - time_mp
            push!(time_MP_hist, time_mp)
            push!(sep_hist, sep)

            # Update MP solution outputs
            push!(capacity_mix, output_mp["Capacity"])
            push!(line_expansion, output_mp["Line expansion"])
            log_detail("New capacity mix: $(round.(output_mp["Capacity"]; digits=2))")
            log_detail("New line expansion: $(round.(output_mp["Line expansion"]; digits=2))")
            _log_iteration_memory!(settings, "mga-master", j, MP, [
                "capacity_mix" => capacity_mix,
                "line_expansion" => line_expansion,
                "UB_hist" => UB_hist,
                "gap_hist" => gap_hist,
            ])

            prune!(cut_pool, MP, j, prune_window_j)

        end
    end
    elapsed = time() - algorithm_start_time
    log_detail("Total elapsed time for algorithm: $(elapsed) seconds")

    if isempty(results)
        # Never hit the convergence branch, so `results` was never populated. Fail loudly
        # and specifically here rather than let the caller crash on a confusing
        # KeyError several frames away.
        error("MGA benders algorithm for case \"$(case_name)\" did not converge within $(J_max) iterations (final gaps: $(round.(gap_hist[end].*100; digits=4))%).")
    end

    # Report results
    results["Elapsed"] = time() - solve_start # whole solve, including the first MP solve (unlike `elapsed`)
    log_detail("Final capacity mix:" * string(results["Capacity per iteration"]))
    log_detail("Final line expansion:" * string(results["Line expansion per iteration"]))
    return results

end