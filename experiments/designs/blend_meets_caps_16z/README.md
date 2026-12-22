# Blends whose parents all meet every cap (16-zone GridFill run)

Companion to `blend_violation_16z`. 240 blends of evaluated portfolios from the same run, chosen by a design LP:
caps on total cost plus 1-3 of system emergency NSE (E/CVaR), system price (E/CVaR) and emissions, and in about a third
of designs one zonal price or zonal NSE cap. **Only portfolios that meet every cap may enter** (the designer's
exclusion at buffer 0), so each blend's weighted parent value meets the caps and every parent does too. What forces a blend is 1-3
planner capacity requirements (a technology's total GW >= or <= a level) that no single allowed portfolio meets.
2-5 parts (150 with 3, 58 with 4, 32 with 2). Seed 20261216.

The question for the evaluation: does the child break a cap that every parent keeps? It can only if it lands above
all its parents. In the 2,000 GridFill blends that happened for NSE hours (1.5%) and zonal emergency NSE (11% of
blend-zones), never for system emergency NSE, prices or emissions.

Files and steps are as in `blend_violation_16z/README.md`, with `Summary_BlendMeet.csv` / `predictions_BlendMeet.csv`
(`least_margin_sd`: how close the nearest parent is to a cap; `capacity_requirements` replaces the broken-caps columns):
```julia
reevaluate_plans_della("blendmeet_16z", "path/to/Summary_BlendMeet.csv";
    inputs_folder = joinpath("inputs", "Inputs_16z_GenX"), settings_overrides = Dict(#= the GridFill run's =#))
```
```
python ../compare_blends.py predictions_BlendMeet.csv outcomes_GridFill.h5 \
    outputs/Test_blendmeet_16z/Summary/outcomes_BlendMeet.h5 outputs/Test_blendmeet_16z/Summary/Summary_BlendMeet.csv
```
In the output, `breaks_cap_pct` and `outside_parent_range_pct` are the columns to read; a child above
`pmax_<metric>` breaks a cap at that metric's tightest possible level.
