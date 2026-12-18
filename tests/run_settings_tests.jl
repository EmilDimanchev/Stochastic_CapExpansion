using Test
using Distributed, YAML

"""
Tests that Della GridFill runs take their sample count from the settings files: settings_della.yaml when it
sets one, otherwise settings.yaml. Run functions used to pass their own count, which silently replaced it.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_run_settings_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

# The "Sampling settings" a Della GridFill run ends up with (run_stochastic_exploration_risk_pareto resolves them the same way)
resolved_sampling(settings, overrides = Dict()) =
    resolve_all_settings(settings, Dict("Sampling settings" => gridfill_sampling_overrides(overrides)))["Sampling settings"]

@testset "Della GridFill runs use the settings' sample count" begin
    for case in ("Inputs_2z_7tech", "Inputs_16z_GenX")
        folder = joinpath(@__DIR__, "..", "inputs", case)
        base = YAML.load_file(joinpath(folder, "settings.yaml"))["Sampling settings"]
        profile = get(YAML.load_file(joinpath(folder, "settings_della.yaml")), "Sampling settings", Dict())
        sampling = resolved_sampling(load_settings(folder; profile = "della"))
        @test sampling["Method"] == "GridFill"
        # Everything but the method is the profile's value, or the base value where the profile has none
        for key in setdiff(keys(base), ("Method", "GridFill"))
            # A nested block takes the profile's keys and keeps the rest of settings.yaml's
            expected = base[key] isa AbstractDict ? merge_settings_profile(base[key], get(profile, key, Dict())) : get(profile, key, base[key])
            @test sampling[key] == expected
        end
    end

    # A profile without a count falls back on settings.yaml; a run script can still override on purpose
    settings = load_settings(joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech"))
    @test resolved_sampling(settings)["Samples"] == settings["Sampling settings"]["Samples"]
    @test resolved_sampling(settings, Dict("Samples" => 7))["Samples"] == 7

    # No Della run function takes its own count again
    for f in (gridfill_test_della, weather_gridfill_test_della)
        @test !any(:n_samples in Base.kwarg_decl(m) for m in methods(f))
    end
end
