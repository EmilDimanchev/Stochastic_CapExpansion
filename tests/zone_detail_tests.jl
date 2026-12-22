using Test, Random

"""
Tests for zone detail in the inputs: line limits by direction (Existing_capacity_back in Network.csv), and energy limits
and heat rates by zone (Energy_limit_CF_z<N>, Heat_rate_MMBtu_per_MWh_z<N> in Technologies.csv). The 16-zone case is only
loaded, never solved.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/zone_detail_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Zone detail" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Parallel flag"] = false
    settings["Cold subproblem rounds"] = 1000 # every solve from scratch
    settings["Run settings"]["Write case files"] = true # so "Net Flow" comes back
    settings["Write all scenarios flag"] = true
    # Loads the 2-zone case with changed Network.csv and Technologies.csv tables
    function load_changed(change_network!, change_technologies! = identity)
        mktempdir() do copy_folder
            for f in readdir(folder)
                cp(joinpath(folder, f), joinpath(copy_folder, f))
            end
            for (file, change!) in (("Network.csv", change_network!), ("Technologies.csv", change_technologies!))
                table = CSV.read(joinpath(folder, file), DataFrame)
                change!(table)
                CSV.write(joinpath(copy_folder, file), table)
            end
            return load_input_data(copy_folder, settings)
        end
    end
    inputs = load_input_data(folder, settings)
    R = length(inputs["Resources"])
    hours = inputs["Set of first periods"][1]:inputs["Set of last periods"][2]
    solve(inp, x, x_line) = begin
        SP = build_subproblem(inp, settings, [1, 1, 1]; hours = hours)
        set_subproblem_capacity!(SP, x, x_line)
        return SP, run_subproblem(SP, inp, settings; minimal_payload = false)
    end
    peak = maximum(sum(inputs["Demand"][hours, :, 1]; dims = 2))
    from_zone(z) = Float64.(inputs["Resource zone map"][:, z] .== 1) .* peak

    @testset "Reading Existing_capacity_back" begin
        @test inputs["Line capacities back"] == inputs["Line capacities"]   # no column: the same both ways
        inp = load_changed(n -> (n.Existing_capacity .= 100.0; n.Existing_capacity_back = [250.0]))
        @test inp["Line capacities"] == [100.0] && inp["Line capacities back"] == [250.0]
        inp = load_changed(n -> (n.Existing_capacity .= 100.0; n.Existing_capacity_back = [missing]))
        @test inp["Line capacities back"] == [100.0]
        @test_throws ErrorException load_changed(n -> (n.Existing_capacity_back = [-1.0]))
    end

    # The line has z1 = 1, z2 = -1, so Existing_capacity is zone 1 to zone 2
    @testset "Each direction has its own limit, loss $loss" for loss in (0.0, 0.05)
        out_mw, back_mw, new_mw = 0.05*peak, 0.02*peak, 0.01*peak
        inp = load_changed(n -> (n.Existing_capacity .= out_mw; n.Existing_capacity_back = [back_mw]; n.Loss_fraction = [loss]))
        for (exporter, limit) in ((1, out_mw), (2, back_mw)), expansion in (0.0, new_mw)
            SP, out = solve(inp, from_zone(exporter), [expansion])
            @test out["coeff"] == 1
            imports = net_line_imports(SP, inp) .* settings["Scaling factor demand"]
            importer = 3 - exporter
            @test minimum(imports[:, exporter]) ≈ -(limit + expansion) rtol = 1e-5            # sent
            @test maximum(imports[:, importer]) ≈ (1 - loss)*(limit + expansion) rtol = 1e-5  # received
        end
    end

    @testset "Cuts with a different limit each way, loss $loss" for loss in (0.0, 0.05)
        inp = load_changed(n -> (n.Existing_capacity .= 0.05*peak; n.Existing_capacity_back = [0.2*peak]; n.Loss_fraction = [loss]))
        rng = MersenneTwister(3)
        points = [(peak*s .* rand(rng, R) .* (rand(rng, R) .< 0.6), 0.1*peak .* rand(rng, 1)) for s in (0.1, 0.4) for _ in 1:4]
        push!(points, (from_zone(1), [0.0]), (from_zone(2), [0.0]))
        outs = [solve(inp, x, l)[2] for (x, l) in points]
        @test any(o -> o["line dual"][1] < 0, outs)
        for (i, (x, l)) in enumerate(points), (j, (x2, l2)) in enumerate(points)
            cut = outs[i]["SP objective"] + outs[i]["capacity dual"]'*(x2 - x) + outs[i]["line dual"]'*(l2 - l)
            @test cut <= outs[j]["SP objective"]*(1 + 1e-6)
        end
        # The slope predicts a small expansion of the line where it carries power out of zone 1
        base, stepped = outs[end-1], solve(inp, from_zone(1), [1.0])[2]
        @test stepped["SP objective"] - base["SP objective"] ≈ base["line dual"][1] rtol = 0.05
    end

    @testset "Heat rates and energy limits by zone" begin
        gas(inp, z) = findfirst(==("Gas-z$z"), inp["Generation resources"])
        row(t) = findfirst(==("Gas"), t.Technology)
        national = CSV.read(joinpath(folder, "Technologies.csv"), DataFrame)
        rate = national.Heat_rate_MMBtu_per_MWh[row(national)]
        inp = load_changed(identity, t -> begin
            t[!, "Heat_rate_MMBtu_per_MWh_z2"] = [name == "Gas" ? 2*rate : missing for name in t.Technology]
            t.Energy_limit_CF = [name == "Gas" ? 0.5 : missing for name in t.Technology]
            t[!, "Energy_limit_CF_z1"] = [name == "Gas" ? 0.3 : missing for name in t.Technology]
        end)
        # Only zone 2's gas costs and emits more, by its extra fuel
        price = inp["Scenario selection"]["Gas"]["Values"]
        @test inp["Variable costs"][gas(inp, 1), :] == inputs["Variable costs"][gas(inputs, 1), :]
        @test inp["Variable costs"][gas(inp, 2), :] ≈ inputs["Variable costs"][gas(inputs, 2), :] .+ rate .* price
        others = setdiff(1:inputs["Number of generation resources"], gas(inp, 2))
        @test inp["Variable costs"][others, :] == inputs["Variable costs"][others, :]
        @test inp["CO2 emission intensities"][others] == inputs["CO2 emission intensities"][others]
        @test inp["CO2 emission intensities"][gas(inp, 2)] ≈ 2*inputs["CO2 emission intensities"][gas(inputs, 2)]
        # Zone 1 has its own energy limit, zone 2 the technology's, and other technologies none
        @test inp["Energy limit fractions"][[gas(inp, 1), gas(inp, 2)]] == [0.3, 0.5]
        @test count(<(1.0), inp["Energy limit fractions"]) == 2
        # Gas alone and short of demand runs right up to each zone's limit
        x = zeros(R); x[gas(inp, 1)] = x[gas(inp, 2)] = 0.1*peak
        SP, _ = solve(inp, x, [0.0])
        generation = value.(SP[:g]) .* settings["Scaling factor demand"]
        for (z, limit) in ((1, 0.3), (2, 0.5)), i in 1:2   # each representative period
            period = (inp["Set of first periods"][i]:inp["Set of last periods"][i]) .- (first(hours) - 1)
            @test sum(generation[gas(inp, z), period]) ≈ limit*length(period)*0.1*peak rtol = 1e-4
        end
    end

    @testset "Conversion writes the new columns" begin
        source, new = mktempdir(), joinpath(mktempdir(), "new")
        _write_toy_genx_case(source)
        generators = CSV.read(joinpath(source, "Generators_data.csv"), DataFrame)
        generators.region = [["NYCW", "NYUP", "PJM"][z] for z in generators.Zone]
        extra = DataFrame(generators[findfirst(==("ccgt_1"), generators.Resource), :])   # a second fleet, in zone 2
        extra.Resource, extra.Zone, extra.region, extra.Heat_Rate_MMBTU_per_MWh, extra.Existing_Cap_MW = ["ccgt_2"], [2], ["NYUP"], [10.0], [600.0]
        CSV.write(joinpath(source, "Generators_data.csv"), vcat(generators, extra))
        variability = CSV.read(joinpath(source, "Generators_variability.csv"), DataFrame)
        variability.ccgt_2 = variability.ccgt_1
        CSV.write(joinpath(source, "Generators_variability.csv"), variability)
        network = CSV.read(joinpath(source, "Network.csv"), DataFrame)
        network.transmission_path_name = ["NYCW_to_NYUP", "NYUP_to_PJM"]
        CSV.write(joinpath(source, "Network.csv"), network)
        t = convert_genx_case(source, new; rep_weeks = 3, weather_years = 1, counts = Dict("Demand" => 1, "Gas" => 1, "Weather" => 1)).technologies
        cc = t[findfirst(==("Gas CC existing"), t.Technology), :]
        @test cc.Heat_rate_MMBtu_per_MWh ≈ (200*8 + 600*10)/800
        @test isequal([cc["Heat_rate_MMBtu_per_MWh_z$z"] for z in 1:3], [8.0, 10.0, missing])
        hydro = t[findfirst(==("Hydro"), t.Technology), :]
        @test isequal([hydro["Energy_limit_CF_z$z"] for z in 1:3], [missing, 0.633, missing])
        written = CSV.read(joinpath(new, "Network.csv"), DataFrame)
        @test written.Existing_capacity == [400.0, 100.0] && written.Existing_capacity_back == [5740.0, 100.0]
        # Fuel costs load from the zone's own rate
        loaded = load_input_data(new, load_settings(new))
        cost(z) = loaded["Variable costs"][findfirst(==("Gas CC existing-z$z"), loaded["Generation resources"]), 1]
        @test cost(2) - cost(1) ≈ 2*loaded["Scenario selection"]["Gas"]["Values"][1]
    end

    @testset "The 16-zone case" begin
        big = joinpath(@__DIR__, "..", "inputs", "Inputs_16z_GenX")
        big_settings = load_settings(big)
        big_settings["Parallel flag"] = false
        inp = load_input_data(big, big_settings)
        zones = ["CA", "ISNE", "MISC", "MISS", "MISW", "NWPP", "NYCW", "NYUP", "PJM", "SOU", "SPP", "SRCA", "SRCE", "SRSG", "TRE", "WECCC"]
        first_zone(l) = zones[findfirst(==(1), inp["Zone map"][l, :])]
        second_zone(l) = zones[findfirst(==(-1), inp["Zone map"][l, :])]
        for l in 1:29
            path = "$(first_zone(l))_to_$(second_zone(l))"
            @test inp["Line capacities back"][l] == get(IPM_CAPACITY_BACK, path, inp["Line capacities"][l])
        end
        @test issubset(keys(IPM_CAPACITY_BACK), ["$(first_zone(l))_to_$(second_zone(l))" for l in 1:29])
        city = findfirst(l -> first_zone(l) == "NYCW" && second_zone(l) == "NYUP", 1:29)
        @test (inp["Line capacities"][city], inp["Line capacities back"][city]) == (2489.0, 5740.0)   # out of, and into, the city
        limits = Dict(inp["Generation resources"] .=> inp["Energy limit fractions"])
        @test all(limits["Hydro-z$z"] == GENX_REGION_ENERGY_LIMITS["Hydro"][zones[z]] for z in 1:16 if haskey(limits, "Hydro-z$z"))
        @test count(<(1.0), inp["Energy limit fractions"]) == 15   # every zone's hydro but New York City's, which has none
    end
end
