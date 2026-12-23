#=========

MGA solves with and without shifted cuts: rounds, time and plans (experiments/mga/mga_shift.jl).

  mga_shift_laptop("mgas")                               2-zone, base settings, one gas and one weather scenario (fast = false: all)
  mga_shift_della("mgas_16z"; inputs_folder = ...)       Della profile
  test_mga_shift_units()                                 tests/mga_shift_tests.jl

Writes outputs/Test_<index>/Summary/mga_shift.csv (a row per shift), mga_shift_solves.csv (a row per MGA solve) and
mga_shift_plans.csv (their capacities). The last two are rewritten after every direction.

==========#

const MGA_SHIFTS = [0.0, 1e-4, 1e-3, 1e-2, 1e-1, 0.0]

function mga_shift(SPs, inputs, settings, test_index; shifts = MGA_SHIFTS, kwargs...)
    folder = joinpath("outputs", "Test_"*string(test_index), "Summary")
    mkpath(folder)
    write_tables(solves, plans) = (CSV.write(joinpath(folder, "mga_shift_solves.csv"), solves); CSV.write(joinpath(folder, "mga_shift_plans.csv"), plans))
    result = compare_mga_shifts(SPs, inputs, settings, shifts; checkpoint = write_tables, kwargs...)
    summary = summarize_mga_shifts(result.solves)
    CSV.write(joinpath(folder, "mga_shift.csv"), summary)
    percent(v) = string(round(100v; sigdigits = 3), "%")
    for r in eachrow(summary)
        @info("MGASHIFT| total | shift $(r.shift) (#$(r.measurement)) | rounds $(r.rounds) ($(percent(r.rounds_change))), $(r.failed_checks) failed checks, $(r.not_converged) not converged | " *
              "$(round(r.seconds; digits = 1)) s ($(percent(r.seconds_change))) | objective change mean $(percent(r.objective_change_mean)), largest $(percent(r.objective_change_largest)) | " *
              "capacity change mean $(percent(r.capacity_change_mean)), largest $(percent(r.capacity_change_largest))")
    end
    log_memory_status("after MGA shift test")
    return (summary = summary, solves = result.solves, plans = result.plans)
end

function mga_shift_laptop(test_index; fast::Bool = true, kwargs...)
    inputs, settings, SPs = _sampling_laptop_setup(; fast = fast)
    return mga_shift(SPs, inputs, settings, test_index; kwargs...)
end

function mga_shift_della(test_index; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), settings_overrides::AbstractDict = Dict(), kwargs...)
    settings = apply_settings_overrides(load_settings(inputs_folder; profile = "della"), settings_overrides)
    inputs = load_input_data(inputs_folder, settings)
    configure_parallel_workers!(settings)
    return mga_shift(build_all_subproblems(inputs, settings), inputs, settings, test_index; kwargs...)
end

test_mga_shift_units(test_index = "mga_shift_units") = include(joinpath(@__DIR__, "..", "..", "tests", "mga_shift_tests.jl"))
