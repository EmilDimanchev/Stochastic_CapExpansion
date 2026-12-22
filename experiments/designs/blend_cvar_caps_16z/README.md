# Blends designed under bad-year (CVaR) limits (16-zone GridFill run)

154 distinct blends from 200 random board designs (`make_designs.js`): least expected total cost under 1-3 `<=` limits, at least one
on a CVaR value (load shedding, NSE cost, price, emissions, or average price in zones 1, 5, 9, 15). The 36 portfolios they blend are
re-solved in the same job, so values by zone are compared on the same code.

```
node make_designs.js <board folder> designs.json                                   # run in this folder
python make_files.py designs.json outcomes_GridFill.h5                             # Summary_ and predictions_BlendCVaR.csv
node ../board_estimates.js <board folder> .                                        # the board's estimates
```
Solved on Della on Dec 17, 2026 (job 19980868, commit 36a98bb, 57 minutes, 262 GB): `Della_experiments/Blend_Eval_16z/cvar_caps.sh`,
results in `outputs/Test_blendcvar_16z`.

Results: 4 of 296 limits broken, all on average price in a zone, by at most 0.33%. The true total cost is 0.05% (median) and at most
0.31% below the ceiling the optimizer minimizes. The outcome file lists futures in the run's order; the board sorts them by demand,
gas and weather level, so reorder before comparing future by future.
