#=====================================

Benders decomposition loops for the two-stage capacity expansion model

The master problem (master_planning.jl) chooses capacities; one economic-dispatch subproblem per
scenario and time block (worker_functions.jl) prices them and returns a cut. Two loops drive this:

  benders_algorithm  cost solve: minimize inv + w·E[op cost] + (1 - w)·CVaR[op cost] (the
                     risk-weight anchors)
  mga_benders        MGA solve: minimize a capacity direction subject to budget constraints on
                     cost (each MGA vector, budget level and wing cap)

Both run the same iteration: solve the master (with cut separation, cut_pool.jl), solve every
subproblem at its plan, compute the bounds, stop at convergence or add one cut per subproblem.
The cost formulas they share (expected_cost, risk_weighted_cost, compute_cvar, ...) and the
end-of-solve work (finish_converged_solve!) are defined below the loops.

Notation: S, F, K: demand, gas price and weather scenario counts; B: time blocks per scenario;
θ: S × F × K operating costs; w: risk weight (1 = expected cost only, 0 = CVaR only); ψ: CVaR tail
fraction ("Value-at-Risk percent"); LB, UB: lower and upper bounds; gap = (UB - LB) / |LB|.
Costs inside the loops are in units of settings["Scaling factor cost"] dollars.

=====================================#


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

"""
    benders_algorithm(inputs, settings, MP, SPs, case_name; Eval_SPs, mapping, risk_aversion_weight, cut_pool, solve_type, mga_vector)

Solves the master's cost objective, inv + w·E[θ] + (1 - w)·CVaR_ψ[θ], by Benders decomposition, where
w is the risk weight MP's objective was set with (set_objective_bendersMP!; `risk_aversion_weight`,
if passed, must agree) and θ the S × F × K scenario operating costs from the subproblems SPs.

Each iteration j solves the master (separate!), solves the subproblems at its plan, and bounds the
objective: LB is the master's objective value (the best so far is kept), UB the cost of the best
plan evaluated so far (inv + w·E[θ] + (1 - w)·CVaR[θ]), gap = (UB - LB) / |LB|. At gap <=
"Convergence tolerance" that best plan, the one UB belongs to, is the answer and is evaluated with the
full payload (evaluate_final_plan!); otherwise one cut per subproblem (scenario × time block) is added. A
solve that hasn't converged after "Max iterations" errors.

- `Eval_SPs`: evaluation subproblems the final plan is also scored on (results "SPs_eval",
  "CVaR_Eval", "Expected Value Eval").
- `mapping`: keep every iterate from the first one within "Mapping gap threshold" (results "All MP/SP outputs per
  iteration", "CVaR_hist", "Expected Value hist", from "first_write"), and turn regularization off
  once the first one is kept. Ignored at w = 0, whose iterates are unbounded in expected cost.
  Mapping needs each iterate's full subproblem results, so it also turns minimal_payload off.
- minimal_payload (internal): during the iterations the subproblems return only what the cuts and
  bounds need; the final evaluation always gets the full payload.
- `cut_pool`, `solve_type`, `mga_vector`: the shared CutPool, the "Prune window" key for this solve,
  and the seed group (0 for the anchors; see seed!).

SPs and Eval_SPs are SubproblemSets; not annotated because worker_functions.jl is included after
this file. Returns the results Dict ("MP", "SPs", "CVaR", "Expected Value", "Gaps", "LB_hist",
"UB_hist", timings, ...).
"""
function benders_algorithm(inputs::Dict, settings::Dict, MP::Model, SPs, case_name::String;
        Eval_SPs = nothing, mapping = false, risk_aversion_weight = nothing, cut_pool = CutPool(settings),
        solve_type::String = "Anchor", mga_vector::Int = 0)
    J_max = max_benders_iterations(settings)
    risk_aversion_weight = bound_risk_weight(MP, risk_aversion_weight)
    solve_start = time()

    # Initialize
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]

    conv_tol = settings["Convergence tolerance"]
    capacity_mix = []
    line_expansion = []
    results = Dict{String, Any}()
    output_mp = Dict{String, Any}()

    Eval_SPs === nothing || log_detail("Evaluation SPs provided. Will use these to catalogue performance in addition to base SPs.")



    # Initializing new bound settings
    LB_hist = [-Inf]
    UB_hist = [Inf]
    time_mp_hist = []
    time_sp_hist = []
    time_reg_hist = []
    
    UB = Inf
    P = inputs["Demand scenario probabilities"]
    P_f = inputs["Gas price scenario probabilities"]
    P_k = inputs["Weather scenario probabilities"]
    VaR_Percent = settings["Value-at-Risk percent"] 
    scale = settings["Scaling factor cost"] # costs in the master are in units of this many $
    # Bounds include CVaR whenever the master's objective does, whatever "Risk aversion flag" says
    risk_aversion_flag = risk_aversion_weight < 1
    expected_value = 0.0
    cvar_estimate = 0.0
    min_UB = Inf
    best_plan = nothing # master outputs of the plan min_UB belongs to
    # Stagnation fallback: if the LB hasn't moved for `lb_stall_limit` iterations, regularization is
    # turned off for the rest of this solve (see the regularization branch).
    mp_settings = master_settings(settings)
    regularization_flag = mp_settings["Regularization flag"]
    regularization_strategy = mp_settings["Regularization strategy"]
    lb_stall_limit = mp_settings["LB stall limit"]
    lb_stall_tol = mp_settings["LB stall tolerance"]
    lb_stall_count = 0
    prune_window_j = prune_window(cut_pool, solve_type)
    gamma = 0.25 # passed to level_set_regularization, which uses LEVEL_SET_GAMMA instead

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
    LB = master_lower_bound(output_mp, risk_aversion_weight, scale)
    capacity_mix_initial = output_mp["Capacity"]
    line_expansion_initial = output_mp["Line expansion"]
    push!(capacity_mix, capacity_mix_initial)
    push!(line_expansion, line_expansion_initial)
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


    
        time_sp = time()
        outputs_sp = run_all_subproblems(SPs, inputs, settings, capacity_mix[j], line_expansion[j], minimal_payload=minimal_payload)
        time_sp = time() - time_sp
        push!(time_sp_hist, time_sp)

        sp_obj_per_iter = scenario_objectives(outputs_sp, S, F, K)
        
        # One cut per subproblem (scenario × time block); sp_obj_per_iter stays per scenario for the UB
        cut_terms = block_cut_terms(outputs_sp)
        _log_iteration_memory!(settings, "benders-subproblem", j, MP, [
            "outputs_sp" => outputs_sp,
            "sp_obj_per_iter" => sp_obj_per_iter,
            "cut_terms" => cut_terms,
        ])
        expected_value = expected_cost(sp_obj_per_iter, P, P_f, P_k)/scale
        cvar_estimate = 0.0
    
        # Always true for a real SubproblemSet; kept for a possible single-scenario comparison case
        if all(scenario_dims(SPs) .>= (1,1,1))
            cvar_estimate = compute_cvar(sp_obj_per_iter, P, P_f, P_k, VaR_Percent)/scale
        end
        

        if risk_aversion_flag
            UB = risk_weighted_cost(output_mp["Inv_cost"]/scale, expected_value, cvar_estimate, risk_aversion_weight)
        else
            UB = expected_value + output_mp["Inv_cost"]/scale
        end
        if UB < min_UB
            min_UB = UB
            best_plan = output_mp
        end
        push!(UB_hist, min_UB)
        
        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Convergence check
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        gap = (min_UB - LB)/abs(LB)
        push!(gaps, gap)
        log_detail("Gap: $(gap * 100)%")
        log_detail("LB: $(round(LB; digits=2)), UB: $(round(min_UB; digits=2)), Time MP: $(round(time_mp; digits=2)) seconds, Time SP: $(round(time_sp; digits=2)) seconds")
        @info(iter_line(case_name, j; gap = gap, LB = LB, UB = min_UB, time_mp = time_mp, time_sp = time_sp, sep = sep_hist[end],
                        live = length(cut_pool.live), time_reg = time_reg_iter))
        if gap < 0 && abs(gap) > 1e-6
            error("Negative gap detected; check model formulation.")
        end


        if gap <= conv_tol    
            log_detail("Convergence achieved with maximum percentage gap of $((gap) * 100)%")
            final_start = time()
            sp_all_results = evaluate_final_plan!(results, best_plan, SPs, Eval_SPs, inputs, settings)
            all_outputs_mp[j] = best_plan
            all_outputs_sp[j] = sp_all_results
            evs[j] = expected_cost(scenario_objectives(sp_all_results, S, F, K), P, P_f, P_k)
            cvars[j] = compute_cvar(scenario_objectives(sp_all_results, S, F, K), P, P_f, P_k, VaR_Percent)
            push!(time_reg_hist, 0.0)
            results["CVaR"] = cvars[j]
            results["Expected Value"] = evs[j]
            results["Capacity per iteration"] = [round.(row; digits=2) for row in capacity_mix]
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
            results["Time final"] = time() - final_start
            break
        else
            if mapping && gap <= settings["Mapping settings"]["Mapping gap threshold"]
                all_outputs_sp[j] = outputs_sp
                cvars[j] = cvar_estimate*scale
                evs[j] = expected_value*scale
                all_outputs_mp[j] = output_mp

                if indicator_written == false
                    indicator_written = true
                    first_write = j
                    regularization_flag = false
                end
            end

            add_cuts!(cut_pool, add_optimality_cuts!(MP, cut_terms.objective, cut_terms.capacity_dual, cut_terms.line_dual,
                                                     capacity_mix[j], line_expansion[j], cut_terms.coeff, inputs, settings, j, case_name))
            log_detail("Running investment problem")
            time_mp = time()
            output_mp_unst, sep = separate!(cut_pool, MP, settings, risk_aversion_weight)
            time_mp = time() - time_mp
            push!(time_mp_hist, time_mp)
            push!(sep_hist, sep)
            LB_unst = master_lower_bound(output_mp_unst, risk_aversion_weight, scale)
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
                    log_detail("Applying level set regularization to master problem")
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
                    end
                    push!(time_reg_hist, time_reg)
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
        error("Benders algorithm for case \"$(case_name)\" did not converge within $(J_max) iterations " *
              "(final gap: $(round(gaps[end]*100; digits=4))%, target: $(round(conv_tol*100; digits=4))%).")
    end

    # Report results
    results["Elapsed"] = time() - solve_start # whole solve, including the first MP solve (unlike `elapsed`)
    log_detail("Final capacity mix:" * string(results["Capacity per iteration"]))
    return results

end

#=====================================
Cost formulas shared by both Benders loops

S, F, K: numbers of demand, gas price and weather scenarios. P, P_f, P_k: their probabilities
(lengths S, F, K), so scenario (s, f, k) has probability P[s]·P_f[f]·P_k[k]. θ: S × F × K operating
cost of every scenario. w: risk weight, 1 for expected cost only, 0 for CVaR only.
=====================================#

"""
    scenario_objectives(outputs, S, F, K)

The S × F × K array θ of operating costs, θ[s,f,k] = outputs[s,f,k]["SP objective"], from the
subproblem results run_all_subproblems returns.
"""
scenario_objectives(outputs, S, F, K) = reshape([outputs[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K))

"""
    expected_cost(θ, P, P_f, P_k)

Probability-weighted operating cost, the sum over (s, f, k) of P[s]·P_f[f]·P_k[k]·θ[s,f,k], with s
varying fastest (the order the loops always summed in, so results are bit-identical).
"""
expected_cost(θ, P, P_f, P_k) = sum(P[s]*P_f[f]*P_k[k]*θ[s,f,k] for s in 1:size(θ, 1), f in 1:size(θ, 2), k in 1:size(θ, 3))

"""
    risk_weighted_cost(inv, ev, cvar, w)

The master's cost objective, inv + w·ev + (1 - w)·cvar: investment cost plus the w-weighted
blend of expected and CVaR operating cost. Summed as w·ev + (1 - w)·cvar + inv, the order the
bounds always used.
"""
risk_weighted_cost(inv, ev, cvar, w) = w*ev + (1-w)*cvar + inv

"""
    master_lower_bound(output_mp, w, scale)

Lower bound LB from a master solve (output_mp, from write_outputs): the master's cost objective
at its solution, in units of `scale` dollars (settings["Scaling factor cost"]). With w < 1 that's
risk_weighted_cost of its investment cost, expected cut estimate ("Expected alpha") and CVaR term;
with w = 1 the CVaR term is left out.
"""
function master_lower_bound(output_mp, w, scale)
    alpha_ev = output_mp["Expected alpha"]/scale
    w < 1 || return alpha_ev + output_mp["Inv_cost"]/scale
    return risk_weighted_cost(output_mp["Inv_cost"]/scale, alpha_ev, output_mp["CVaR term"]/scale, w)
end

"""
    evaluate_final_plan!(results, plan, SPs, Eval_SPs, inputs, settings)

The work both Benders loops do once a solve has converged: solve every subproblem in SPs at the final
`plan` (a master solution, from write_outputs) with the full payload, not just what the cuts need. The
master isn't solved again: by now its cuts have been pruned, so it could return a plan that was never
checked for convergence. With evaluation subproblems Eval_SPs
(not `nothing`), the plan is also solved on those, and their results, operating-cost CVaR and
expected value go in `results` as "SPs_eval", "CVaR_Eval" and "Expected Value Eval" (scenario
probabilities from inputs["Full ... scenario probabilities"]). Sets results["MP"] (`plan`) and
results["SPs"] (S × F × K subproblem results) and returns the latter.
"""
function evaluate_final_plan!(results, plan, SPs, Eval_SPs, inputs, settings)
    sp_all_results = run_all_subproblems(SPs, inputs, settings, plan["Capacity"], plan["Line expansion"]; minimal_payload=false)
    results["MP"] = plan
    results["SPs"] = sp_all_results
    if Eval_SPs !== nothing
        log_detail("Evaluating the final plan on evaluation SPs to track performance on these scenarios.")
        outputs_sp_eval = run_all_subproblems(Eval_SPs, inputs, settings, plan["Capacity"], plan["Line expansion"]; minimal_payload=false)
        (S_eval, F_eval, K_eval) = scenario_dims(Eval_SPs)
        P_eval = inputs["Full Demand scenario probabilities"]
        P_f_eval = inputs["Full Gas price scenario probabilities"]
        P_k_eval = inputs["Full Weather scenario probabilities"]
        θ_eval = scenario_objectives(outputs_sp_eval, S_eval, F_eval, K_eval)
        results["SPs_eval"] = outputs_sp_eval
        results["CVaR_Eval"] = compute_cvar(θ_eval, P_eval, P_f_eval, P_k_eval, settings["Value-at-Risk percent"])
        results["Expected Value Eval"] = expected_cost(θ_eval, P_eval, P_f_eval, P_k_eval)
    end
    return sp_all_results
end

# True when one plan meets every budget of an MGA solve. `gaps` holds that plan's relative gap to each
# budget, (cost - budget)/|budget|; a plan under a budget (gap <= 0) meets it however far under it is.
budgets_met(gaps, settings) = maximum(gaps) <= max(settings["Budget convergence tolerance"], settings["Convergence tolerance"])

"""
    compute_cvar(SP_obj, P, P_f, P_k, VaR_Percent)

CVaR at tail fraction ψ = VaR_Percent of the S × F × K operating costs SP_obj: the probability-
weighted mean of the worst ψ share of outcomes, with scenario (s, f, k) weighted P[s]·P_f[f]·P_k[k]
(normalized to sum to 1). The scenario on the tail's boundary counts with the part of its
probability that fits (_cvar_tail_weights_sorted).
"""
function compute_cvar(SP_obj, P, P_f, P_k, VaR_Percent)
    ψ = VaR_Percent # tail fraction: CVaR is the mean of the worst ψ share of outcomes
    if !(0.0 < ψ <= 1.0)
        throw(ArgumentError("VaR_Percent must be in (0, 1]. Got $(ψ)."))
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
    sorted_indices, tail_weights = _cvar_tail_weights_sorted(sp_obj_flat, prob_flat, ψ)
    sp_obj_sorted = sp_obj_flat[sorted_indices]

    tail_weighted_sum = 0.0
    last_in_tail = something(findlast(!iszero, tail_weights), 0)
    for i in 1:last_in_tail
        tail_weighted_sum += sp_obj_sorted[i] * tail_weights[i]
    end

    return tail_weighted_sum / ψ
end

# Tail weights behind compute_cvar: sort outcomes descending and take probability mass
# greedily until ψ is used up (the boundary scenario gets a fractional weight).
# Returns the sort order and the weight of each sorted outcome (zeros after the tail);
# the weights sum to ψ. `prob_flat` must already be normalized.
function _cvar_tail_weights_sorted(sp_obj_flat::AbstractVector, prob_flat::AbstractVector, ψ::Real)
    sorted_indices = sortperm(sp_obj_flat; rev = true)
    prob_sorted = prob_flat[sorted_indices]
    weights = zeros(length(sp_obj_flat))

    remaining_tail_mass = ψ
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
# dot(w, θ) / ψ == compute_cvar(θ, ...) and dot(w, g) / ψ is the CVaR subgradient.
function cvar_tail_weights(θ::AbstractVector, p::AbstractVector, ψ::Real)
    p_norm = p ./ sum(p)
    sorted_indices, weights_sorted = _cvar_tail_weights_sorted(θ, p_norm, ψ)
    weights = zeros(length(θ))
    weights[sorted_indices] = weights_sorted
    return weights
end

"""
    mga_benders(inputs, settings, MP, SPs, budgets, case_name; Eval_SPs, mapping, cut_pool, solve_type, mga_vector,
                cut_shift, cut_center)

Solves an MGA problem by Benders decomposition: MP's objective is a capacity direction
(set_objective_bendersMP!(MP, "Capacity", ...)) and `budgets` holds the budget constraints on cost
already in MP (budget type => right-hand side, or for "Transformed" a Dict with "budget",
"transform_cvar" and "transform_sys"; see add_budget_constraint_bendersMP).

Each iteration solves the master, solves the subproblems at its plan and, per budget type, takes
the budget's right-hand side as LB and that plan's cost under that type as UB (costs in units of
settings["Scaling factor cost"]): gap = (UB - LB) / |LB|, negative when the plan is under budget. The
solve has converged when one plan meets every budget at once (budgets_met). That plan is the master's
optimum over the cuts so far, so no plan within the budgets goes further along the direction. It's
the answer, and is evaluated with the full payload (evaluate_final_plan!); otherwise one cut per
subproblem is added. The gaps and UBs aren't running minima: an earlier plan that met one budget says
nothing about this one. "System_Weighted_CVaR" budgets use settings["Risk aversion weight"] as w.

`Eval_SPs`, `mapping`, minimal_payload, `cut_pool` and `mga_vector` work as in benders_algorithm
(here mapping is never switched off and regularization is not used). `solve_type` is "Budget", "EV
cap" or "CVaR cap", the keys of Cut settings' "Prune window". Returns the results Dict.

With `cut_shift` > 0 the subproblems are solved at the plan moved that fraction of the way toward `cut_center`
(capacities then lines; see cut_shift.jl), and the plan's own cost is estimated from those cuts. An estimate is never
above the true cost, so once it meets the budgets the plan itself is solved (evaluate_final_plan!), and only that
decides. If it fails, its cuts are added instead of the shifted ones and the solve goes on. Such a round counts in
"Time SP hist" and in results["Failed plan checks"].
"""
function mga_benders(inputs::Dict, settings::Dict, MP::Model, SPs, budgets::Dict, case_name::String;
        Eval_SPs = nothing, mapping = false, cut_pool = CutPool(settings), solve_type::String = "Budget",
        mga_vector::Int = 0, cut_shift::Real = 0.0, cut_center::Union{AbstractVector{<:Real}, Nothing} = nothing)
    shifted = cut_shift > 0
    shifted && cut_center === nothing && error("mga_benders: cut_shift needs a cut_center to move plans toward.")
    shifted && mapping && error("mga_benders: mapping records each plan's own costs, so it can't run with a cut_shift.")
    failed_checks = 0
    J_max = max_benders_iterations(settings)
    solve_start = time()

    # Initialize
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]

    Eval_SPs === nothing || log_detail("Evaluation SPs provided. Will use these to catalogue performance in addition to base SPs.")


    capacity_mix = []
    line_expansion = []
    results = Dict{String, Any}()
    output_mp = Dict{String, Any}()


    # Initializing new bound settings
    UB_hist = []
    time_MP_hist = []
    time_SP_hist = []
    time_wait_hist = []


    budget_types = collect(keys(budgets))
    UBs = [Inf for _ in budget_types]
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
    scale = settings["Scaling factor cost"] # costs in the master are in units of this many $
    risk_aversion_weight = settings["Risk aversion weight"]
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

    # This plan's cost under each budget type
    function set_budget_costs!()
        for (i, budget_type) in enumerate(budget_types)
            if budget_type == "System_Expected"
                UBs[i] = expected_value + output_mp["Inv_cost"]/scale
            elseif budget_type == "System_Weighted_CVaR"
                UBs[i] = risk_weighted_cost(output_mp["Inv_cost"]/scale, expected_value, cvar_estimate, risk_aversion_weight)
            elseif budget_type == "CVaR"
                UBs[i] = cvar_estimate
            elseif budget_type == "System_CVaR"
                UBs[i] = cvar_estimate + output_mp["Inv_cost"]/scale
            elseif budget_type == "Expected"
                UBs[i] = expected_value
            elseif budget_type == "Transformed"
                UBs[i] = budgets["Transformed"]["transform_cvar"]*cvar_estimate + budgets["Transformed"]["transform_sys"]*(expected_value + output_mp["Inv_cost"]/scale)
                log_detail("Transformed UB: $(UBs[i]), CVaR: $(cvar_estimate), Expected: $(expected_value), Inv_cost: $(output_mp["Inv_cost"]/scale)")
            else
                error("Budget type $(budget_type) not recognized for UB calculation.")
            end
        end
    end

    for j in 1:J_max
        log_detail("*** Iteration: $j")

        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Subproblems
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 
        # Actual sps
        log_detail("Running economic dispatch sub-problems")


    
        time_sp = time()
        x_cut, line_cut = capacity_mix[j], line_expansion[j]       # where this round's cuts are taken
        if shifted
            plan = vcat(x_cut, line_cut)
            moved = shift_toward(plan, cut_center, cut_shift)
            x_cut, line_cut = moved[1:length(x_cut)], moved[length(x_cut)+1:end]
        end
        outputs_sp = run_all_subproblems(SPs, inputs, settings, x_cut, line_cut, minimal_payload=minimal_payload)
        time_wait = turn_wait(SPs)      # for the workers, when parallel MGA masters share them
        time_sp = time() - time_sp - something(time_wait, 0.0)
        push!(time_SP_hist, time_sp)
        time_wait === nothing || push!(time_wait_hist, time_wait)

        sp_obj_per_iter = scenario_objectives(outputs_sp, S, F, K)
        
        # One cut per subproblem (scenario × time block); sp_obj_per_iter stays per scenario for the UB
        cut_terms = block_cut_terms(outputs_sp)
        shifted && (sp_obj_per_iter = cut_costs_off_plan(cut_terms, plan .- moved))
        _log_iteration_memory!(settings, "mga-subproblem", j, MP, [
            "outputs_sp" => outputs_sp,
            "sp_obj_per_iter" => sp_obj_per_iter,
            "cut_terms" => cut_terms,
        ])

        


        #=============

        Compute convergence metrics and update bounds

        ============#
        # Make UB cost estimates based on current SP solutions
        expected_value = expected_cost(sp_obj_per_iter, P, P_f, P_k)/scale
        cvar_estimate = 0.0
        # Always true for a real SubproblemSet; kept for a possible single-scenario comparison case
        if isnothing(Eval_SPs) || all(scenario_dims(SPs) .>= (1,1,1))
            cvar_estimate = compute_cvar(sp_obj_per_iter, P, P_f, P_k, VaR_Percent)/scale
        end


        set_budget_costs!()
        push!(UB_hist, copy(UBs))

        
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # MARK: Convergence check
        # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        for (i, type) in enumerate(budget_types)
            gaps[i] = (UBs[i] - LBs[i])/abs(LBs[i])
            log_detail("Budget type: $(type), Gap: $(round(gaps[i], digits=4) * 100)%, LB: $(round(LBs[i], digits=6)), " *
                       "UB: $(round(UBs[i], digits=6)), Time MP: $(round(time_mp; digits=2)) seconds, Time SP: $(round(time_sp; digits=2)) seconds")
        end
        @info(iter_line(case_name, j; gap = [t => gaps[i] for (i, t) in enumerate(budget_types)], UB = [t => UBs[i] for (i, t) in enumerate(budget_types)],
                        time_mp = time_mp, time_sp = time_sp, time_wait = time_wait, sep = sep_hist[end], live = length(cut_pool.live)))
        push!(gap_hist, deepcopy(gaps))

        # Shifted cuts only estimate the plan's cost, so it's solved itself before it can be the answer
        sp_checked, time_check = nothing, 0.0
        if shifted && budgets_met(gaps, settings)
            time_check = @elapsed sp_checked = evaluate_final_plan!(results, output_mp, SPs, Eval_SPs, inputs, settings)
            θ_checked = scenario_objectives(sp_checked, S, F, K)
            expected_value, cvar_estimate = expected_cost(θ_checked, P, P_f, P_k)/scale, compute_cvar(θ_checked, P, P_f, P_k, VaR_Percent)/scale
            set_budget_costs!()
            gaps .= (UBs .- LBs)./abs.(LBs)
            UB_hist[end], gap_hist[end] = copy(UBs), copy(gaps)
            if !budgets_met(gaps, settings)
                log_detail("The shifted cuts put this plan within the budgets, but its own gap is $(maximum(gaps)*100)%. Adding its cuts.")
                failed_checks += 1
                push!(time_SP_hist, time_check)
                empty!(results)
                cut_terms, x_cut, line_cut = block_cut_terms(sp_checked), capacity_mix[j], line_expansion[j]
            end
        end

        if budgets_met(gaps, settings)
            log_detail("Convergence achieved with maximum percentage gap of $((maximum(gaps)) * 100)%")
            final_start = time()
            sp_all_results = sp_checked === nothing ? evaluate_final_plan!(results, output_mp, SPs, Eval_SPs, inputs, settings) : sp_checked
            θ_final = scenario_objectives(sp_all_results, S, F, K)
            ev_final, cvar_final = expected_cost(θ_final, P, P_f, P_k), compute_cvar(θ_final, P, P_f, P_k, VaR_Percent)
            if mapping 
                all_outputs_mp[j] = output_mp
                all_outputs_sp[j] = sp_all_results
                evs[j] = ev_final
                cvars[j] = cvar_final

                results["CVaR_hist"] = cvars[first_write:j]
                results["Expected Value hist"] = evs[first_write:j]
                results["All SP outputs per iteration"] = all_outputs_sp[first_write:j]
                results["All MP outputs per iteration"] = all_outputs_mp[first_write:j]
                results["first_write"] = first_write
            end
            results["Time MP hist"] = time_MP_hist
            results["Time SP hist"] = time_SP_hist
            SPs.turn === nothing || (results["Time wait hist"] = time_wait_hist)
            results["Expected Value"] = ev_final
            results["Capacity per iteration"] = [round.(row; digits=2) for row in capacity_mix]
            results["Line expansion per iteration"] = [round.(row; digits=2) for row in line_expansion]
            results["CVaR"] = cvar_final
            results["UB_hist"] = UB_hist
            results["Gaps"] = gap_hist
            results["Sep hist"] = sep_hist
            results["Live cuts at start"] = live_cuts_at_start

            log_detail("Gaps at convergence: $(gap_hist[end])")
            results["Time final"] = time() - final_start + time_check
            results["Failed plan checks"] = failed_checks
            break
        else
            # Every iterate from the first one within the threshold on: write_mapping_results stops at a missing one
            if mapping && (indicator_written || maximum(gaps) <= settings["Mapping settings"]["Mapping gap threshold"])
                all_outputs_sp[j] = outputs_sp
                cvars[j] = cvar_estimate*scale
                evs[j] = expected_value*scale
                all_outputs_mp[j] = output_mp

                if indicator_written == false
                    indicator_written = true
                    first_write = j
                end
            end

            add_cuts!(cut_pool, add_optimality_cuts!(MP, cut_terms.objective, cut_terms.capacity_dual, cut_terms.line_dual,
                                                     x_cut, line_cut, cut_terms.coeff, inputs, settings, j, case_name))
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