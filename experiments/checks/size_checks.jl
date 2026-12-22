#=========

Size of the monolithic (extensive-form) equivalent of the Benders decomposition, for any input folder.

  monolithic_size(folder; profile = nothing)

The monolith is the master's capacity variables (x, x_line) and their bound rows, plus one copy of the
operating problem per scenario. alpha is left out (the operating costs go straight into the objective),
and so are each subproblem's fixed copies of x and x_line, which are the master's own variables there.
"Constraints" are rows of the constraint matrix; variable bounds and fixings are not counted. The
subproblems hold their capacity limits as bounds (CapacityBounds), which only works because capacity is
fixed there. In the monolith it's a variable, so those limits are added back as rows.
Time blocks ("Subproblems per scenario") don't change the monolith, so one subproblem per scenario is built.

Subproblem sizes are the same in every scenario (demand and gas only change the RHS and costs), so one
subproblem per weather scenario is built and the totals are multiplied out. The sizes of a few
demand/gas corners are checked to be the same rather than assumed. Weather can change the nonzeros
(zero availability), so those are summed over the weather scenarios.

Builds every model on the main process, one subproblem at a time; no solves. The 16-zone case takes
about 6 minutes on the laptop (2,016 hours, ~1M variables per subproblem).

test_monolithic_size checks the counts against the formulation in build_subproblem, written out by hand.

==========#

_matrix_rows(model) = num_constraints(model; count_variable_in_set_constraints = false)
_matrix_nonzeros(model) = count(!iszero, JuMP.lp_matrix_data(model).A)

# Rows and nonzeros of a subproblem's capacity limits once capacity is a variable: one row per generation
# and storage limit and two per flow, each linking two variables (one where availability is zero)
function _capacity_limit_size(SP)
    bounds = SP.ext[:Capacity_bounds]
    n_limits = length(SP[:g]) + (haskey(SP, :e) ? 3*length(SP[:e]) : 0)
    n_flow_rows = 2*length(bounds.flows) + length(bounds.one_way)   # a line with losses has a variable per direction
    return (rows = n_limits + n_flow_rows, nonzeros = n_limits + length(bounds.variables) + 2*n_flow_rows)
end

function monolithic_size(folder::String; profile::Union{Nothing,String} = nothing, settings = load_settings(folder; profile = profile), verbose::Bool = true)
    settings = deepcopy(settings)
    settings["Parallel flag"] = false
    settings["Subproblems per scenario"] = 1
    inputs = load_input_data(folder, settings)
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]
    N = S * F * K
    R = inputs["Number of generation resources"] + inputs["Number of storage resources"]
    L = inputs["Number of lines"]

    MP = build_planning_model(inputs, settings)
    master_vars = num_variables(MP) - length(MP[:alpha])
    master_rows = _matrix_rows(MP)
    master_nonzeros = _matrix_nonzeros(MP) # alpha is in no row of a cut-free master
    fixed_capacities = count(is_fixed, MP[:x])
    MP = nothing

    sizes = Dict{NTuple{3,Int},NTuple{2,Int}}()
    sp_nonzeros = 0
    for (s, f, k) in unique(vcat([(1, 1, k) for k in 1:K], [(S, F, 1), (S, 1, K), (1, F, K)]))
        SP = build_subproblem(inputs, settings, [s, f, k])
        sizes[(s, f, k)] = (num_variables(SP) - R - L, _matrix_rows(SP) + _capacity_limit_size(SP).rows)
        if (s, f) == (1, 1)
            sp_nonzeros += (_matrix_nonzeros(SP) + _capacity_limit_size(SP).nonzeros) * S * F # SP coefficients on x, x_line stay: they link to the master
        end
        SP = nothing
        GC.gc()
    end
    sp_vars, sp_rows = first(values(sizes))
    all(==((sp_vars, sp_rows)), values(sizes)) || error("Subproblem sizes differ across scenarios, so they can't be multiplied out: $(sizes)")

    total_vars = master_vars + N * sp_vars
    total_rows = master_rows + N * sp_rows
    result = (folder = folder, scenarios = N, S = S, F = F, K = K, hours = inputs["Number of periods"],
        capacities = R, fixed_capacities = fixed_capacities, lines = L,
        master_vars = master_vars, master_rows = master_rows,
        sp_vars = sp_vars, sp_rows = sp_rows,
        total_vars = total_vars, total_rows = total_rows, total_nonzeros = master_nonzeros + sp_nonzeros,
        # CVaR: u per scenario and ζ, plus one row u >= op cost - ζ per scenario (as cvar_tail in the master)
        cvar_total_vars = total_vars + N + 1, cvar_total_rows = total_rows + N)

    if verbose
        col(n) = lpad(n, 14)
        println("\n=== Monolithic size: $(folder)")
        println("Scenarios $N (S=$S, F=$F, K=$K), $(result.hours) hours each; $R capacities ($fixed_capacities fixed), $L lines")
        println("Master (no alpha):  $(col(master_vars)) vars $(col(master_rows)) rows")
        println("Per scenario:       $(col(sp_vars)) vars $(col(sp_rows)) rows")
        println("Monolithic:         $(col(total_vars)) vars $(col(total_rows)) rows $(col(result.total_nonzeros)) nonzeros")
        println("Monolithic + CVaR:  $(col(result.cvar_total_vars)) vars $(col(result.cvar_total_rows)) rows")
    end
    return result
end

# Checks monolithic_size on the 2-zone inputs (a few scenarios, CRM on and off) against the
# subproblem's size written out by hand from build_subproblem.
function test_monolithic_size(test_index = "monolithic_size")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    for crm_flag in (true, false)
        settings = load_settings(folder)
        settings["CRM flag"] = crm_flag
        settings["Scenarios"]["Demand"]["Count"] = 1
        settings["Scenarios"]["Gas"]["Count"] = 2
        settings["Scenarios"]["Weather"]["Count"] = 2
        result = monolithic_size(folder; settings = settings, verbose = false)

        inputs = load_input_data(folder, settings)
        T, Z, L = inputs["Number of periods"], inputs["Number of zones"], inputs["Number of lines"]
        G, O = inputs["Number of generation resources"], inputs["Number of storage resources"]
        segs = length(settings["Max nse"])
        n_periods = length(inputs["Set of first periods"])
        energy_limited = count(<(1.0), inputs["Energy limit fractions"])
        links = Z > 1 ? L : 0
        crm = crm_flag ? Z : 0
        # g, y, z_dch/z_ch/e, flow, vCRMSlack
        sp_vars = T * (G + segs * Z + 3 * O + links + crm)
        # max_load_shedding, capacity_limit, power_balance, transmission_limit(_negative), CRM,
        # storage (state of charge, discharge <= stored, energy, charge, discharge, charge + discharge), energy limits
        sp_rows = T * (segs * Z + G + Z + 2 * links + crm + 6 * O) + energy_limited * n_periods
        master_rows = (G + O - result.fixed_capacities) + L

        @assert result.scenarios == 4 "expected 4 scenarios, got $(result.scenarios)"
        @assert result.sp_vars == sp_vars "CRM $crm_flag: $(result.sp_vars) subproblem variables, formulation gives $sp_vars"
        @assert result.sp_rows == sp_rows "CRM $crm_flag: $(result.sp_rows) subproblem rows, formulation gives $sp_rows"
        @assert result.master_vars == G + O + L "master variables without alpha should be x and x_line"
        @assert result.master_rows == master_rows "master rows should be the capacity and line bounds"
        @assert result.total_vars == result.master_vars + 4 * sp_vars
        @assert result.total_rows == master_rows + 4 * sp_rows
    end
    @info("[$(test_index)] PASSED: monolithic sizes match the formulation, CRM on and off.")
    return true
end
