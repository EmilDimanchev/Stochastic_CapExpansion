# Past regional differences, used to draw the 2045 scenarios

Read by `src/inputs/Draw_scenarios.jl` and its test. Copied from web pages on Dec 22, 2026.

- `gas_prices.csv`: gas price to power plants by state, $/Mcf in that year's dollars
  ([EIA](https://www.eia.gov/dnav/ng/ng_pri_sum_a_EPG0_PEU_DMcf_a.htm)); blank where EIA withholds it. Henry Hub yearly average, $/MMBtu
  ([EIA](https://www.eia.gov/dnav/ng/hist/rngwhhdA.htm)). CPI: December values from PowerGenome's `cpi_data.csv`.
- `state_load.csv`: yearly electricity use by state, MWh, 2010-2024
  ([ReEDS](https://github.com/ReEDS-Model/ReEDS/blob/main/inputs/load/EIA_loadbystate.csv), from EIA).
- `zone_state_shares.csv`: share of each state's population in each zone, from PowerGenome-tools' `z90/state-pop-fraction.csv` and
  `~/PowerGenome_16z_2045/settings/model_definition.yml` on Della.
