# Blends from a varied mix of board designs (16-zone GridFill run)

500 distinct blends from 797 random board designs (`make_designs.js`), to refit the board's blend corrections on blends like
the ones the board makes. The CVaR set (`../blend_cvar_caps_16z`) had one design type and 154 blends; this one varies:

- objective: least expected total cost (167 blends), the cost score at risk weight 0.1-0.9 (159), worst-case regret (88), expected
  emissions (58), bad-year total cost (28); cost tolerance 1-5%
- 1-3 limits, `<=` and `>=` (`>=` only where the board allows it: not on CVaR, not on operating cost), drawn between the 5th and
  60th (`<=`) or 40th and 95th (`>=`) percentile of the portfolios within the tolerance. 1,110 limits over the 500 blends:
  - system-wide wholesale price, emergency load shedding, unserved energy, NSE cost, emissions, operating cost (expected and CVaR): 252
  - one zone's wholesale price, average hourly price or operating cost (expected and CVaR): 303
  - generation, system-wide and by zone, and the clean share: 221
  - wind generation by zone and hydro, which the board refuses to limit (`NO_LIMIT`); solved with the engine directly: 130
  - capacity of a technology family, system-wide or in one zone, and new transmission: 203
- distance to the nearest parent: median 20 GW (quartiles 10-43, max 149), between the board's own designs (~14) and GridFill's (56)

The board's engine solves each design as the board would, confidence pass included. 95 designs had no feasible blend and 251 picked one
evaluated portfolio; both are skipped. Blends that several designs reached are merged, keeping the tightest limit per quantity and direction.

Parts per blend: 301 with 2, 152 with 3, 43 with 4, 4 with 5. `calib.json` only takes 3-part blends (`parents`/`weights` are
fixed at 3), so refitting on this set needs that format to take 2 to 5 parts.

The blends draw on 546 portfolios (264 of them GridFill samples), all re-solved in the same job so values by zone are compared on
the same code. 70 of them were already re-solved at commit 36a98bb (Parents and CVaR jobs), too few to be worth leaving out.

```
node make_designs.js <board folder> designs.json [500]                             # run in this folder; about 70 s
python make_files.py designs.json outcomes_GridFill.h5                             # Summary_ and predictions_BoardMix.csv
node ../board_estimates.js <board folder> .                                        # the board's estimates
```
The board folder needs `m/p.z*.json` and `m/ocz.z*.json` as well as `m/pt.z*.json` (zonal wholesale price and operating cost limits).
Made from board version 1797554526-45f8 (`outputs/dashboard_16z/board_dec17`).

`predictions_BoardMix.csv` adds to the CVaR set's columns: `lam`, `tau`, `distance` (GW), `floors`/`floor_limits` (`>=` limits in
file units) and `board_limits` (every limit, as `<sense> <board quantity> <limit>` in board units). `caps`/`limits` keep only `<=`
limits on quantities `compare_blends.py` computes, which is what it checks for breaks; it doesn't check `floors`. Generation,
capacity and zonal wholesale price and operating cost limits are only in `board_limits`, and their true values come from the
re-evaluation's other outputs, not the outcome file.

Solved on Della on Dec 17-18, 2026 (job 19994367, commit 36a98bb, 64 workers on 32 cores, 4 h 35 min, 251 GB of 288):
`Della_experiments/Blend_Eval_16z/board_mix.sh`, results in `outputs/Test_boardmix_16z`, copied to `outputs/della_16z_dec17/`.
The parents match the GridFill run within 0.00035% of expected operating cost. Every blend's true expected operating cost is below
its proven ceiling (median 0.18%, max 1.8% below). The job log's "differs from the saved run by at most 0.372%" compares the blends
with the board's estimates, which `board_estimates.js` wrote into the Summary.

## Della job
`Della_experiments/Blend_Eval_16z/board_mix.jl`, copied from `cvar_caps.jl`:
```julia
# Solves 500 blends of varied board designs and the 546 portfolios they are made of, with the inputs and settings of the
# 16-zone GridFill run. The parents are included so values by zone are compared on the same code. No Benders.
# Summary_BoardMix.csv is made on the Mac (experiments/designs/board_mix_16z).
# Writes outputs/Test_boardmix_16z/Summary/{Summary,outcomes}_BoardMix.*
input_csv = joinpath(@__DIR__, "Summary_BoardMix.csv")
include("../../MGA_Tests.jl")   # leaves the working directory at the repository root
@time reevaluate_plans_della("boardmix_16z", input_csv; inputs_folder = joinpath("inputs", "Inputs_16z_GenX"))
```
`board_mix.sh`, copied from `cvar_caps.sh` with `--job-name=Blend_board_mix`, `--output="board_mix.out"`, `--mem-per-cpu=9G`,
`--time=9:00:00` and `board_mix.jl`.

Estimate (from jobs 19924117, 19924118, 19973748, 19980868, all 32 workers): portfolios are solved 64 at a time, 940-1,380 s a batch.
1,046 portfolios are 17 batches, about 5.2 h (4.5-6.5 h). Peak memory hardly depends on the number of portfolios: 247 GB for 64,
250 GB for 190 and 240, so about 262 GB here; 9 GB × 32 = 288 GB adds 10%. The CVaR job's 262 GB ran at 97.5%.
