# Reference data for the single-scenario optima (16 zones)

What the December 17, 2026 run (`outputs/della_16z_dec17/outcomes_GridFill.h5`, SHA-256 `aa2fe364d578...`, 2,611 plans) says about
C\*(ω), the least cost if scenario ω were certain. Used by `experiments/mga/single_scenario.jl` for its checks 1-3.

- `reference_bounds.csv`: per scenario, a lower bound on C\*(ω) (an LP over the capacity limits and the saved run's cuts), the cheapest
  saved plan and its cost (an upper bound), and the share of saved plans outside the 10% near-optimal set at each bound.
- `reference_plans.csv`: that cheapest plan's investment and operating cost ($) and its 373 capacities (MW). Rewrite it with
  `prepare_single_scenario_reference("path/to/outcomes_GridFill.h5")`.

That run is older than the 16-zone line losses (`b00a795`) and the line limits, hydro and heat rates by zone (`8bb2b1d`), so these files
only fit code and inputs from before them. Later runs need `reference_folder = nothing`, or both files rebuilt from a newer run.
