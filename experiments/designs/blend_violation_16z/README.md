# Blends whose parents each break a limit (16-zone GridFill run)

240 blends of evaluated portfolios from `outcomes_GridFill.h5` / `Summary_GridFill (7).csv`, chosen the way the designer
chooses them: an LP over blend weights with a total-cost cap plus 1-4 caps on estimated quantities (system emergency NSE
E or CVaR, system price E or CVaR, emissions, and in about a third of the designs one zonal price or zonal NSE cap), at
limits that **no single evaluated portfolio meets but a blend does**. So every parent of every blend breaks at least one
cap. The objective is a random capacity aggregate (min/max a technology's GW) or a random metric, to spread the vertices.
2-5 parts each (165 with 3, 65 with 4). Seed 20261215.

## Files
- `Summary_BlendViolation.csv`: Summary format, readable by `read_summary_plans` (`experiments/mga/design_evaluation.jl`).
  `Index`, the 373 capacity columns in MW (weighted parent capacities), `Investment_Cost` (exact), `EV_OpCost` and
  `CVaR_OpCost` (the planner board's estimates), `EV_OpCost_Ceiling` and `CVaR_OpCost_Ceiling` (the parents' weighted
  values, which the true cost can't exceed), `Parents`, `Weights`.
- `predictions_BlendViolation.csv`: per blend, the caps, limits, binding caps, which caps each parent breaks, the least and
  largest parent violation (in standard deviations of the metric over all 2,611 portfolios), and for 40 metrics the
  board's estimate (`est_`), the weighted parent value (`interp_`), parent min/max and weighted parent spread. The caps and
  binding caps were chosen on the weighted parent values.
- `../board_estimates.js`: fills in the board's estimates, using the board's own engine and data:
  `node experiments/designs/board_estimates.js <board folder> experiments/designs/blend_violation_16z`
- `../compare_blends.py`: after evaluation, child vs estimate per metric: error, how often the child is above the
  estimate, outside the parents' range, and whether the caps hold.

The scripts that chose the blends were never saved here.

## Reading the estimates
- Zonal NSE and NSE hours aren't unique when costs tie. The parents were solved before the Dec 16 capacity-bounds change and
  the blends after it, so those metrics can't be compared between them.
- For system emergency NSE, NSE cost, price and emissions, and for average zonal prices, the board's bias correction grows with
  the distance to the nearest parent (since Dec 17, 2026; before, one fixed number overcorrected these blends). The form was
  chosen with these evaluated blends in view, so judge it next on new ones.

## Evaluate (on Della, with the GridFill run's own inputs and settings)
```julia
include("experiments/MGA_Tests.jl")
reevaluate_plans_della("blendviol_16z", "path/to/Summary_BlendViolation.csv";
    inputs_folder = joinpath("inputs", "Inputs_16z_GenX"),
    settings_overrides = Dict(#= the same overrides the GridFill run used, e.g. "Subproblems per scenario" => 12 =#))
```
Writes `outputs/Test_blendviol_16z/Summary/Summary_BlendViolation.csv` and `outcomes_BlendViolation.h5`.
The saved op costs are estimates, not earlier solves. In the Dec 16 evaluation they were within 0.4% of the evaluated ones, so a
warning from `reevaluate_summary_plans` about a difference above 1% deserves a look. `rows = 1:8` runs a trial.

## Compare
```
python ../compare_blends.py predictions_BlendViolation.csv outcomes_GridFill.h5 \
    outputs/Test_blendviol_16z/Summary/outcomes_BlendViolation.h5 \
    outputs/Test_blendviol_16z/Summary/Summary_BlendViolation.csv blend_errors.csv
```
