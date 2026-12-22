using Test, Random

"""
Tests for transmission losses (Loss_fraction in Network.csv; the flow variables of build_subproblem in
src/model/benders/worker_functions.jl). The 16-zone case is only loaded, never solved.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/line_loss_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

# A lossy flow limit written as a row, like with_capacity_rows in capacity_bounds_tests.jl does for lossless ones
function with_one_way_rows(SP)
    b = SP.ext[:Capacity_bounds]
    delete_upper_bound.(b.one_way)
    for (v, l, existing) in zip(b.one_way, b.one_way_lines, b.one_way_existing)
        @constraint(SP, v <= (existing + SP[:x_line][l])*b.flow_factor)
    end
    return SP
end

@testset "Line losses" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Parallel flag"] = false
    settings["Cold subproblem rounds"] = 1000 # every solve from scratch
    settings["Run settings"]["Write case files"] = true # so "Net Flow" comes back
    settings["Write all scenarios flag"] = true
    inputs = load_input_data(folder, settings)
    R, scale_demand = length(inputs["Resources"]), settings["Scaling factor demand"]
    with_loss(loss) = merge(inputs, Dict{String,Any}("Line losses" => [loss]))
    hours = inputs["Set of first periods"][1]:inputs["Set of last periods"][2]
    build(loss; settings = settings) = build_subproblem(with_loss(loss), settings, [1, 1, 1]; hours = hours)
    solve!(SP, loss, x, x_line; settings = settings) = (set_subproblem_capacity!(SP, x, x_line); run_subproblem(SP, with_loss(loss), settings; minimal_payload = false))

    # All capacity in one zone, so the line has to carry power: into zone 2 (forward or reverse, whichever the zone
    # map makes it) and, with the zones swapped, the other way
    in_zone(z) = inputs["Resource zone map"][:, z] .== 1
    peak = maximum(sum(inputs["Demand"][hours, :, 1]; dims = 2))
    from_zone(z) = Float64.(in_zone(z)) .* (0.5*peak)
    line = [0.2*peak]

    @testset "Reading Loss_fraction" begin
        @test inputs["Line losses"] == [0.0]   # the 2-zone case has no such column
        mktempdir() do copy_folder
            for f in readdir(folder)
                cp(joinpath(folder, f), joinpath(copy_folder, f))
            end
            network = CSV.read(joinpath(folder, "Network.csv"), DataFrame)
            write_loss(value) = (network.Loss_fraction = [value]; CSV.write(joinpath(copy_folder, "Network.csv"), network))
            write_loss(0.028)
            @test load_input_data(copy_folder, settings)["Line losses"] == [0.028]
            write_loss(2.8)   # a percentage where a share is needed
            @test_throws ErrorException load_input_data(copy_folder, settings)
        end
    end

    @testset "EPA losses of the 16-zone case" begin
        @test epa_line_loss("CA_to_NWPP") == 0.028
        @test epa_line_loss("MISC_to_PJM") == 0.024
        @test epa_line_loss("SPP_to_SRSG") == 0.028   # tie to WECC
        @test epa_line_loss("SPP_to_TRE") == 0.024
        @test (@test_logs (:warn,) epa_line_loss("Here_to_There")) == 0.0
        # The committed file matches the rule, with the zones in the case's order
        zones = ["CA", "ISNE", "MISC", "MISS", "MISW", "NWPP", "NYCW", "NYUP", "PJM", "SOU", "SPP", "SRCA", "SRCE", "SRSG", "TRE", "WECCC"]
        network = CSV.read(joinpath(@__DIR__, "..", "inputs", "Inputs_16z_GenX", "Network.csv"), DataFrame)
        ends(row) = [zones[z] for z in 1:16 if row["z$z"] != 0]
        @test nrow(network) == 29
        @test all(row.Loss_fraction == epa_line_loss(join(ends(row), "_to_")) for row in eachrow(network))
    end

    @testset "Converting a GenX case" begin
        genx = DataFrame(Network_Lines = [1, 2], z1 = [1, 1], z2 = [-1, 0], z3 = [0, -1], Line_Max_Flow_MW = [400, 100], Line_Max_Reinforcement_MW = [400, 100],
                         Line_Reinforcement_Cost_per_MWyr = [5.0, 0.0], Line_Loss_Percentage = [0.1, 0.12])
        @test !("Loss_fraction" in names(_genx_network(genx, 3)))   # no region names to go by
        genx.transmission_path_name = ["PJM_to_SRCA", "CA_to_SRSG"]
        @test _genx_network(genx, 3).Loss_fraction == [0.024, 0.028]
    end

    @testset "No loss leaves the model as it was" begin
        SP = build(0.0)
        b = SP.ext[:Capacity_bounds]
        @test isempty(b.one_way) && isempty(SP[:reverse_flow]) && length(b.flows) == length(SP[:flow])
        @test line_import_factors(inputs["Zone map"], [0.0]) == (inputs["Zone map"], -inputs["Zone map"])
        # A vanishing loss, with its two variables per flow, gives the lossless cost
        for z in 1:2
            @test solve!(build(1e-9), 1e-9, from_zone(z), line)["SP objective"] ≈ solve!(SP, 0.0, from_zone(z), line)["SP objective"] rtol = 1e-6
        end
    end

    @testset "The receiving zone gets the energy sent less the loss" begin
        loss = 0.05
        for z in 1:2
            SP = build(loss)
            out = solve!(SP, loss, from_zone(z), line)
            @test out["coeff"] == 1
            sent = abs.(out["Net Flow"][:, 1])
            @test maximum(sent) > 0
            imports = net_line_imports(SP, with_loss(loss))
            other = 3 - z
            @test all(imports[:, z] .<= 1e-6) && all(imports[:, other] .>= -1e-6)
            @test imports[:, z] ≈ -sent atol = 1e-6
            @test imports[:, other] ≈ (1 - loss) .* sent atol = 1e-6
            # Each zone's hourly balance, from the solution rather than the model's own rows
            G, Z = inputs["Number of generation resources"], 2
            zone_sum(values, rows) = [sum(values[r, t] for r in axes(values, 1) if inputs["Resource zone map"][rows[r], zone] == 1; init = 0.0) for t in axes(values, 2), zone in 1:Z]
            storage_rows = G+1:R
            net_storage = value.(SP[:z_dch]) .- value.(SP[:z_ch])
            balance = zone_sum(value.(SP[:g]), 1:G) .+ zone_sum(net_storage, storage_rows) .+ imports .+ value.(SP[:total_nse]) .- value.(SP[:demand])
            @test maximum(abs, balance) <= 1e-5
            # The reported annual net imports add up to minus the losses
            weights = inputs["Period weights"][hours, 1]
            @test sum(zonal_outcome(out, "net_imports")) ≈ -loss*sum(weights .* sent)*scale_demand rtol = 1e-6
        end
    end

    @testset "Losses raise cost, more with a higher loss" begin
        for z in 1:2
            costs = [solve!(build(loss), loss, from_zone(z), line)["SP objective"] for loss in (0.0, 0.028, 0.1, 0.5)]
            @test issorted(costs) && costs[1] < costs[end]
        end
    end

    @testset "Cuts with losses, CRM $crm" for crm in (false, true)
        loss, crm_settings = 0.05, merge(settings, Dict{String,Any}("CRM flag" => crm))
        crm_inputs = crm == settings["CRM flag"] ? inputs : load_input_data(folder, crm_settings)
        lossy = merge(crm_inputs, Dict{String,Any}("Line losses" => [loss]))
        build_one() = build_subproblem(lossy, crm_settings, [1, 1, 1]; hours = hours)
        run!(SP, (x, l)) = (set_subproblem_capacity!(SP, x, l); run_subproblem(SP, lossy, crm_settings; minimal_payload = true))
        rng = MersenneTwister(5)
        points = [(peak*s .* rand(rng, R) .* (rand(rng, R) .< 0.7), 0.2*peak .* rand(rng, 1)) for s in (0.1, 0.3, 0.6) for _ in 1:4]
        push!(points, (from_zone(1), line), (from_zone(2), line))
        SP, rows_SP = build_one(), with_one_way_rows(build_one())
        outs = [run!(SP, p) for p in points]
        @test any(o -> o["line dual"][1] < 0, outs)   # the line is worth something somewhere
        for ((x, l), out) in zip(points, outs)
            # Same cost and line slope as with the limits as rows, where x_line's own dual is the whole slope
            fix.(rows_SP[:x_line], l)
            fix.(rows_SP[:x], x)
            b = rows_SP.ext[:Capacity_bounds]
            for (v, factor, r) in zip(b.variables, b.factors, b.resources)
                set_upper_bound(v, factor*x[r])
            end
            prepare_subproblem_start!(rows_SP, crm_settings)
            optimize!(rows_SP)
            @test out["coeff"] == 1
            @test out["SP objective"] ≈ objective_value(rows_SP)*settings["Scaling factor cost"] rtol = 1e-7
            @test out["line dual"] ≈ dual.(FixRef.(rows_SP[:x_line])).*settings["Scaling factor cost"] rtol = 1e-6 atol = 1e-5
        end
        # A cut never exceeds the true cost
        for (i, (x, l)) in enumerate(points), (j, (x2, l2)) in enumerate(points)
            cut = outs[i]["SP objective"] + outs[i]["capacity dual"]'*(x2 - x) + outs[i]["line dual"]'*(l2 - l)
            @test cut <= outs[j]["SP objective"]*(1 + 1e-6)
        end
    end
end
