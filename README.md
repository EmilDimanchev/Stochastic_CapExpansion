# Stochastic_CapExpansion

Risk-averse, stochastic capacity expansion with Benders decomposition, and modelling-to-generate-
alternatives (MGA) on top of it to sample the near-optimal space of plans.

- The **master problem** chooses capacity (resources and lines) and holds the Benders cuts. Its
  objective is investment cost plus a weighted mix of expected operating cost and its CVaR.
- The **subproblems** dispatch each scenario (gas price × weather × demand), optionally split into
  temporal blocks, and run in parallel on Distributed workers.
- The **MGA driver** solves anchor plans across risk weights, then explores the space within a cost
  budget along random capacity directions, with optional budget tightening, wing caps on
  Inv + CVaR / Inv + EV, and GridFill sampling of the interior. It can export the cuts (HDF5) so the
  operating cost of any plan can be estimated without new solves.

The math for per-block cuts and the CVaR rows is in `docs/benders_block_cuts.pdf`.

## Setup (first time only)

From the repository root:

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Gurobi needs a license; on a laptop without one, set `Solver: "HiGHS"` in the settings (the
laptop settings already do).

## Running

```
julia --project=.
julia> include("experiments/MGA_Tests.jl")
julia> risk_pareto_tighten_test_laptop("my_run")
```

`MGA_Tests.jl` loads the code (on every worker too) and all the experiment runners. Each runner
takes a `test_index`, a name for the run's output folders. Laptop runners read
`inputs/Inputs_2z_7tech`; Della runners load the same folder with `load_settings(folder; profile = "della")`.
For a quick run, lower the scenario counts before loading the inputs, keeping at least one above 1:

```julia
settings = load_settings("inputs/Inputs_2z_7tech")
settings["Scenarios"]["Gas"]["Count"] = 1
inputs = load_input_data("inputs/Inputs_2z_7tech", settings)
```

## Layout

```
src/                  the model; loaded by src/Stochastic_CapExpansion.jl (file list and order there)
  inputs/             input loading, the scenario list, conversion of old, GenX and PowerGenome folders, costs
  model/benders/      master problem, subproblems and workers, the cut pool, the Benders loop
  model/sampling/     GridFill: plan bank, cut-based bounds, sampling and evaluation
  model/mga_vectors.jl  MGA directions
  results/            results files, the outcome file (HDF5), the cut export, run and memory logs
  settings/           settings loading and checks
experiments/
  MGA_Tests.jl        entry point: include this, then call a runner or check
  mga/                the MGA drivers (risk_pareto.jl) and their settings and budget schedules
  runs/               laptop and Della entry points
  checks/             diagnostic checks (test_* functions) and the golden-run regression check
tests/                unit tests
inputs/               input folders (settings.yaml and the case CSVs)
docs/                 notes on the method
```

`DATA_SOURCES_16z_2045.md` is the living record of where every input of the 2045 16-zone case comes from and how it was changed.
Whoever changes an input updates its row in the same commit.

## Scenarios

The model works on one list of scenarios, `inputs["Scenarios"]` (`src/inputs/scenario_table.jl`), filled in one of two ways:

- **A grid**: every combination of the demand and gas levels in `settings.yaml` and the weather years in `Weather_library.csv`.
- **A list**: `Scenarios.csv` in the input folder, one row per scenario with its probability, weather year, and demand and gas price by zone.
  The settings' `Scenarios` block may then hold only `Subset`, the numbers of the scenarios to run. `inputs/Inputs_16z_2045` works this way.

`select_scenarios(inputs, numbers)` keeps some of the scenarios of either kind and rescales their probabilities.

## Results

Each run writes one folder per solve under its results folder, and a Summary folder with one row
per plan (`write_exploration_results!`). Results by plan, scenario and zone go in
`Summary/outcomes_<name>.h5` (layout in `src/results/Write_outcomes.jl`). The run log prints one
`ITER|` line per Benders iteration and one `SOLVE|` line per solve; `parse_run_log(path)`
(`src/results/Run_log.jl`) reads them into DataFrames.

## Tests

Unit tests, from the repository root:

```
julia --project=. -e 'using Distributed; include("experiments/MGA_Tests.jl"); include("tests/level_set_tests.jl")'
```

The checks in `experiments/checks/` are functions: include `MGA_Tests.jl`, then call one, e.g.
`test_cut_pool()`. Before and after a refactor, the golden run should give identical outputs:

```
julia --project=. experiments/checks/golden_run.jl <out_dir> 2> <out_dir>.log
julia --project=. experiments/checks/golden_compare.jl <baseline_dir> <out_dir>
```
