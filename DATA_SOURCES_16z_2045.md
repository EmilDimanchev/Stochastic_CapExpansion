# Data sources for the 2045 version of the 16-zone case

The living record of every input: where it comes from, what was done to it, what makes it, and how far along it is. The case is
`inputs/Inputs_16z_2045`, built on Dec 22, 2026. This file doesn't describe `Inputs_16z_GenX`, whose notes are in its own `Conversion_notes.md`.

**When you change an input, its source or its method, change its row here in the same commit**, and the "Last updated" line. The commentable
copy is the "Data sources" tab of https://claude.ai/artifact/X7zDwNf5TAM67QpDejDp9m; this file is the one to trust if they differ.

Last updated: 2026-12-22

Status:
- **Built**: made by a script and checked.
- **In case**: built, and in `inputs/Inputs_16z_2045`.
- **Open**: needs a decision.
- **Chosen**: the value is agreed but isn't in any input file yet.
- **Not started**

Shared rules: money is in 2025 dollars; hours are US Central Standard Time (UTC-6) all year; weather years are 2007-2013 and 2016-2023, the same
ones for load, wind and solar, 8,760 hours each. "AEO" is EIA's Annual Energy Outlook 2026, Alternative Electricity case unless stated. "ATB" is NREL's
Annual Technology Baseline 2025 v2. "PowerGenome data" is its December 15, 2026 release (software 0.11.0, ReEDS zone set `z90`).

Where things are, on Della:
- Scripts and settings: `~/PowerGenome_16z_2045` (`README.md` there; `sbatch build.sh NAME` rebuilds everything on a compute node)
- Current PowerGenome output: `$P/output/full_A` (job 20433825, 2026-12-22; `check_output.py` passed)
- Demand as CSV, for the converter: `demand_to_csv.py` turns `$P/derived/demand_pathways.parquet` into `demand_pathways.csv`
- Data: `/scratch/gpfs/JENKINS/ml6802/PowerGenome_data`, called `$P` below

To rebuild the case, copy `$P/output/full_A` and `$P/derived/demand_{pathways,zones}.csv` to the Mac, include `experiments/MGA_Tests.jl` and run
`convert_powergenome_case(powergenome_folder, demand_folder, "inputs/Inputs_16z_2045"; overwrite = true)` (`src/inputs/Convert_powergenome.jl`,
about 15 seconds). It never replaces a real `Scenarios.csv`. 2020 dollars become 2025 dollars at × 1.2439 (consumer prices, 258.811 to 321.943).

## Demand

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Hourly shape by zone | NREL state load profiles for 2045: `baseline`, `ira_low` and `decarb` pathways, 15 weather years | States split among zones by population; × 1.05 for grid losses; already in Central time; December 31 is missing in leap years | `make_demand.py` → `$P/derived/demand_pathways.parquet` | In case |
| National level | AEO for the centre; the spread is our judgement | Median 5,800 TWh; 5th and 95th percentiles 5,200 and 6,900. Shifted log-normal 4,480 + 1,320·exp(0.37 z), cut at the 1st and 99th percentiles. A scenario blends the two pathways around its level (`blend_weights`); below the lowest pathway, that one is scaled down | `make_demand.py` (rules); `Draw_scenarios.jl` (draws) | In case |
| Zone shares | AEO Table 54 (baseline case, the only one by region), 2045 sales | AEO regions mapped to zones with `inputs/aeo_regions_2045.csv`. Each zone's profile is scaled on its 15-year average (0.77 in CA to 1.17 in SPP at the median), so hot and cold years keep their extra energy | `make_demand.py` → `$P/derived/demand_zones.csv` | In case |
| Data centres | AEO Table 5, server electricity use | 408 TWh (428 with losses), flat in every hour and never scaled. Split by regional growth in commercial sales, 2025-2045. **The split is our assumption**; EV charging also drives that growth | `make_demand.py` | In case |
| Rooftop solar capacity | PowerGenome data by region; national total from AEO | Every zone × one factor: 76.8 → 192 GW, because the demand above counts load that rooftop solar serves | `make_demand.py` → `$P/derived/distributed_capacity_2045.parquet` | In case |
| Unserved-energy costs | `Inputs_16z_GenX` | Numbers kept, read as 2025 dollars: $2,000 / 1,800 / 1,100 / 400 per MWh | – | In case |

## Existing plants

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Capacity by zone | EIA plant list (September 2026) in PowerGenome data | Units in service by the end of 2030, removed at the listed retirement date or the age limit, whichever is earlier (`inputs/age_limits.csv`: coal 70, batteries 15). Hydro, pumped hydro, geothermal and biomass always stay | `make_fleet.py` → `$P/derived/existing_generators_2045.csv` | In case |
| Plant location | EPA region where known (`inputs/plant_ipm_regions.csv`), otherwise ReEDS region | An estimated 21 GW (1.5%) lands in a neighbouring zone | `make_plant_map.py` | In case |
| Heat rates | PowerGenome data (EIA plant data) | Averaged by technology and zone | PowerGenome | In case |
| Fixed and variable operating costs | `Inputs_16z_GenX`, by technology and zone. PowerGenome's own fixed costs look too low to decide retirements ($0 for all solar and most wind; $59 per kW-yr for nuclear against $231). See "Where the old case's operating costs come from" below | Converted from 2020 to 2025 dollars. A zone with none of a technology in the old case pays the technology's average. Oil and internal-combustion plants are in "Gas CT existing", at its costs and on gas | `Convert_powergenome.jl` | In case |
| Wind and solar output | PowerGenome's existing-plant profiles | One average profile per technology and zone, shifted from UTC | PowerGenome | In case |
| Hydro energy limits | EPA Platform v6 Table 3-8, as in `Inputs_16z_GenX` | Same limit for run-of-river plants (37 GW), which can therefore shift output within a week. PowerGenome's hydro output for all 15 years could replace it | – | In case |
| Pumped hydro storage | PowerGenome data | Energy from its MWh by zone (4 to 48 hours); 89% efficient each way | PowerGenome | In case |
| Outage rates | `Inputs_16z_GenX` (industry averages, `GENX_OUTAGE_RATES`) | None | – | In case |

### Where the old case's operating costs come from

The current case's folder doesn't say. PowerGenome's older code (`powergenome/nrelatb.py`, checked in v0.6.3) has formulas consistent with its values:

| Plants | Original source |
|---|---|
| Coal, gas | EIA's study of generating-unit costs (Sargent & Lundy, 2019), 2017 dollars, by plant size. Coal and most gas values include yearly capital upkeep; coal also rises with age |
| Nuclear | Idaho National Laboratory, 2016, "Economic and Market Challenges Facing the U.S. Nuclear Fleet": $177,000-315,000 per MW-yr by plant size, less fuel and variable costs; the code assumes 2015 dollars |
| Hydro, geothermal | Fixed values in that code ($44.56 and $198.04 per kW-yr, 2017 dollars), with no source given |
| Wind, solar | NREL ATB through that code; the exact edition isn't matched |

## New plants

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Plant costs and heat rates | ATB, Moderate, R&D case | Average of entry years 2031-2045: overnight cost plus financing during construction, without grid connection; × PowerGenome's regional multipliers. **Don't use PowerGenome's annual costs**: they assume a 20-year life. Compute them from `capex_mw`, `regional_cost_multiplier` and `interconnect_capex_mw` with our lives (30 years, batteries 15) | PowerGenome | In case |
| Solar and land-based wind sites | PowerGenome candidate sites: 405,484 solar (35.8 TW), 76,806 wind (4.1 TW) | Each site goes to the zone it connects to (PowerGenome-tools' method, commit 4f6d4bf8). Ranked by cost per MWh into tiers ending at 50%, 150% and 300% of the zone's median annual demand; the rest is left out | `make_site_groups.py`, `make_tiers.py` → `$P/new_resource_groups/{solar,onshorewind}_tiers.csv` | In case |
| Offshore wind sites | NREL ReEDS supply curve (Zenodo 22771083; ReEDS commit 2f583ff5), 7,801 sites | 18 without costs dropped. Zone set by where the cable lands. One fixed and one floating tier per zone, up to 50% of demand | `make_tiers.py` → `$P/new_resource_groups/offshorewind_{fixed,floating}_tiers.csv` | In case |
| Hourly output of new sites | PowerGenome data (solar, land-based wind); NREL ReEDS (offshore) | Capacity-weighted average over each tier's sites. Kept in UTC here; PowerGenome shifts it. The offshore file's listed capacity factors aren't its profiles' averages, so those are recomputed | `make_tiers.py` → `$P/new_resource_groups/*_profiles.parquet` | In case |
| Grid connection, wind and solar | PowerGenome-tools (2018 dollars); ReEDS for offshore (2023 dollars) | Averaged by tier, then converted to 2025 dollars. Most land tiers cost more than ATB's $110/kW: solar $51-1,908, land-based wind $118-1,338 (2018 dollars) | `make_tiers.py` | In case |
| Battery size and cost | ATB | 4 hours: $340/kW plus $153/kWh, so $953/kW. The proposal said $985, from ATB's 4-hour battery; PowerGenome's split into power and energy gives 3% less | PowerGenome | In case |
| CO2 transport and storage | `Inputs_16z_GenX`: $27 per tonne captured in 2020 dollars, worked out from its operating cost ($15.22/MWh is $6 plus $27 a tonne) | $33.6 per tonne in 2025 dollars, added to carbon capture's variable cost. Added after the proposal and confirmed on Dec 22, 2026: ATB leaves it out, and the tax credit requires storage | `Convert_powergenome.jl` | In case |
| Grid connection, gas and batteries | ATB | $110/kW everywhere; the old case had none | `settings/resources.yml` | In case |
| Financing rate | ATB without tax credits | 4.3% real for every technology | – | In case |

## Fuel and policy

| Input | Source | What was done to it | Status |
|---|---|---|---|
| Gas price level | AEO Henry Hub, 2045; the spread is our judgement | Median $5.00/MMBtu, log-normal with sigma 0.43, cut at the 1st and 99th percentiles (1.8-13.6) | In case |
| Gas price by zone | AEO baseline case, 2045 regional prices | Fixed difference from Henry Hub, $/MMBtu: New York -1.1, PJM -0.8, New England -0.7, California +0.8, Southwest +1.1; full list in section 3 of the proposal | In case |
| Biomass | `Inputs_16z_GenX` | $5 in 2020 dollars, so $6.22/MMBtu. **Not in the proposal** | In case |
| Coal, uranium, oil | AEO, 2045 | $2.47, $0.49 and $22.74/MMBtu in every zone, no carbon price | In case |
| Tax credits | Sections 48E, 45Y and 45Q as amended July 2025 | Averaged over entry in 2031-2045. Batteries 12.5% off capital cost; carbon capture about $16 per tonne captured; wind and solar none. In the files: `Capex_credit` (batteries, off plant cost but not grid connection), `Capture_credit_per_t` | In case |

## Transmission

| Input | Source | What was done to it | Status |
|---|---|---|---|
| Line limits by direction, losses | EPA Platform v6, as in `Inputs_16z_GenX` | None | In case |
| Expansion costs | `Inputs_16z_GenX` | Converted to 2025 dollars. Lines 14 and 27, which had no cost, get the other lines' average per MW | In case |

## Scenarios and time

| Input | Source | What was done to it | Status |
|---|---|---|---|
| 125 joint scenarios | Drawn from the demand, gas and weather inputs above | Equally likely; each has its own demand by zone, gas price by zone and weather year. Drawn in equal-probability slices (a Latin hypercube), so the set matches each distribution closely and the draws are close to uncorrelated; each weather year appears 8 or 9 times. Rules in `Scenario_rules.yaml`; rebuild with `write_joint_scenarios("inputs/Inputs_16z_2045"; overwrite = true)` (`src/inputs/Draw_scenarios.jl`) → `Scenarios.csv` | In case |
| Zone shares of demand, by scenario | Electricity use by state, 2010-2024 (EIA, through ReEDS' `EIA_loadbystate.csv`), in `inputs/Scenario_history_16z` | Log share varies with standard deviation 0.11 around the AEO share: zone shares moved by that much from 2010 to 2024, and NREL's and AEO's 2045 shares differ by about as much. **Our assumption**: the same spread in every zone, independent between zones and of the national level | In case |
| Zone gas deviations, by scenario | EIA gas prices to power plants by state less Henry Hub, 2010-2025 without 2021, in `inputs/Scenario_history_16z` | Added to the fixed differences; they average zero, with a standard deviation of $0.22 (Texas) to $1.58/MMBtu (NWPP). Measured correlations are halved, because they rest on 15 years at most. Each zone uses one state it covers at least part of (Idaho for NWPP, though most of Idaho is in WECCC). **Our assumptions**: one state speaks for a zone, MISS uses Texas because EIA withholds most years for its own states, and past spreads hold in 2045. A deviation can't more than halve a price, which binds in 26 of 2,000 zone prices and raises the average by about $0.06 in New England and $0.05 in NWPP | In case |
| Representative weeks | The 15 weather years above | 12 weeks per year, chosen on median demand, wind and solar, and shared by the year's scenarios. The weeks with the highest demand (in each pathway too), highest demand less wind and solar, and lowest wind and solar are always kept. Annual energy is restored by zone. National peaks are within 1.2% of the full year's; 9% of zone-years have a zone peak more than 5% low, but every zone's highest peak over the 15 years is within 2% of the full record's. Dates in `Representative_weeks.csv` | In case |
| Reserve margins, other settings | `Inputs_16z_GenX` | None. The reserve margin stays off | In case |
