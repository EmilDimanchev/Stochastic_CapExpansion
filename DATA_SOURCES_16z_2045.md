# Data sources for the 2045 version of the 16-zone case

The living record of every input: where it comes from, what was done to it, what makes it, and how far along it is. The case will be
`inputs/Inputs_16z_2045` (git-ignored, not built yet). It doesn't describe `Inputs_16z_GenX`, whose notes are in its own `Conversion_notes.md`.

**When you change an input, its source or its method, change its row here in the same commit**, and the "Last updated" line. The commentable
copy is the "Data sources" tab of https://claude.ai/artifact/X7zDwNf5TAM67QpDejDp9m; this file is the one to trust if they differ.

Last updated: 2026-12-22

Status:
- **Built**: made by a script on Della and checked.
- **Open**: needs a decision.
- **Chosen**: the value is agreed but isn't in any input file yet.
- **Not started**

Shared rules: money is in 2025 dollars; hours are US Central Standard Time (UTC-6) all year; weather years are 2007-2013 and 2016-2023, the same
ones for load, wind and solar, 8,760 hours each. "AEO" is EIA's Annual Energy Outlook 2026, Alternative Electricity case unless stated. "ATB" is NREL's
Annual Technology Baseline 2025 v2. "PowerGenome data" is its December 15, 2026 release (software 0.11.0, ReEDS zone set `z90`).

Where things are, on Della:
- Scripts and settings: `~/PowerGenome_16z_2045` (`README.md` there; `sbatch build.sh NAME` rebuilds everything on a compute node)
- Current PowerGenome output: `$P/output/full_A` (job 20433825, 2026-12-22; `check_output.py` passed)
- Data: `/scratch/gpfs/JENKINS/ml6802/PowerGenome_data`, called `$P` below

## Demand

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Hourly shape by zone | NREL state load profiles for 2045: `baseline`, `ira_low` and `decarb` pathways, 15 weather years | States split among zones by population; × 1.05 for grid losses; already in Central time; December 31 is missing in leap years | `make_demand.py` → `$P/derived/demand_pathways.parquet` | Built |
| National level | AEO for the centre; the spread is our judgement | Median 5,800 TWh; 5th and 95th percentiles 5,200 and 6,900. Shifted log-normal 4,480 + 1,320·exp(0.37 z), cut at the 1st and 99th percentiles. A scenario blends the two pathways around its level (`blend_weights`); below the lowest pathway, that one is scaled down | `make_demand.py` (rules only; the draws come with the scenarios) | Built |
| Zone shares | AEO Table 54 (baseline case, the only one by region), 2045 sales | AEO regions mapped to zones with `inputs/aeo_regions_2045.csv`. Each zone's profile is scaled on its 15-year average (0.77 in CA to 1.17 in SPP at the median), so hot and cold years keep their extra energy | `make_demand.py` → `$P/derived/demand_zones.csv` | Built |
| Data centres | AEO Table 5, server electricity use | 408 TWh (428 with losses), flat in every hour and never scaled. Split by regional growth in commercial sales, 2025-2045. **The split is our assumption**; EV charging also drives that growth | `make_demand.py` | Built |
| Rooftop solar capacity | PowerGenome data by region; national total from AEO | Every zone × one factor: 76.8 → 192 GW, because the demand above counts load that rooftop solar serves | `make_demand.py` → `$P/derived/distributed_capacity_2045.parquet` | Built |
| Unserved-energy costs | `Inputs_16z_GenX` | Numbers kept, read as 2025 dollars: $2,000 / 1,800 / 1,100 / 400 per MWh | – | Chosen |

## Existing plants

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Capacity by zone | EIA plant list (September 2026) in PowerGenome data | Units in service by the end of 2030, removed at the listed retirement date or the age limit, whichever is earlier (`inputs/age_limits.csv`: coal 70, batteries 15). Hydro, pumped hydro, geothermal and biomass always stay | `make_fleet.py` → `$P/derived/existing_generators_2045.csv` | Built |
| Plant location | EPA region where known (`inputs/plant_ipm_regions.csv`), otherwise ReEDS region | An estimated 21 GW (1.5%) lands in a neighbouring zone | `make_plant_map.py` | Built |
| Heat rates and variable operating costs | PowerGenome data (EIA plant data and ATB) | Averaged by technology and zone | PowerGenome | Built |
| Fixed operating costs | Not settled | PowerGenome's look too low to decide retirements: $0 for all solar and most wind; medians per kW-yr of $59 nuclear (current case $231), $23 coal ($67) and $8 combined cycle ($12). Proposed: keep the current case's, converted from 2020 to 2025 dollars | – | **Open** |
| Wind and solar output | PowerGenome's existing-plant profiles | One average profile per technology and zone, shifted from UTC | PowerGenome | Built |
| Hydro energy limits | EPA Platform v6 Table 3-8, as in `Inputs_16z_GenX` | None. PowerGenome's hydro output for all 15 years could replace it | – | Chosen |
| Outage rates | `Inputs_16z_GenX` (industry averages, `GENX_OUTAGE_RATES`) | None | – | Chosen |

## New plants

| Input | Source | What was done to it | Made by → file | Status |
|---|---|---|---|---|
| Plant costs and heat rates | ATB, Moderate, R&D case | Average of entry years 2031-2045: overnight cost plus financing during construction, without grid connection; × PowerGenome's regional multipliers. **Don't use PowerGenome's annual costs**: they assume a 20-year life. Compute them from `capex_mw`, `regional_cost_multiplier` and `interconnect_capex_mw` with our lives (30 years, batteries 15) | PowerGenome | Built |
| Solar and land-based wind sites | PowerGenome candidate sites: 405,484 solar (35.8 TW), 76,806 wind (4.1 TW) | Each site goes to the zone it connects to (PowerGenome-tools' method, commit 4f6d4bf8). Ranked by cost per MWh into tiers ending at 50%, 150% and 300% of the zone's median annual demand; the rest is left out | `make_site_groups.py`, `make_tiers.py` → `$P/new_resource_groups/{solar,onshorewind}_tiers.csv` | Built |
| Offshore wind sites | NREL ReEDS supply curve (Zenodo 22771083; ReEDS commit 2f583ff5), 7,801 sites | 18 without costs dropped. Zone set by where the cable lands. One fixed and one floating tier per zone, up to 50% of demand | `make_tiers.py` → `$P/new_resource_groups/offshorewind_{fixed,floating}_tiers.csv` | Built |
| Hourly output of new sites | PowerGenome data (solar, land-based wind); NREL ReEDS (offshore) | Capacity-weighted average over each tier's sites. Kept in UTC here; PowerGenome shifts it. The offshore file's listed capacity factors aren't its profiles' averages, so those are recomputed | `make_tiers.py` → `$P/new_resource_groups/*_profiles.parquet` | Built |
| Grid connection, wind and solar | PowerGenome-tools (2018 dollars); ReEDS for offshore (2023 dollars) | Averaged by tier, then converted to 2025 dollars. Most land tiers cost more than ATB's $110/kW: solar $51-1,908, land-based wind $118-1,338 (2018 dollars) | `make_tiers.py` | Built |
| Grid connection, gas and batteries | ATB | $110/kW everywhere; the old case had none | `settings/resources.yml` | Chosen |
| Financing rate | ATB without tax credits | 4.3% real for every technology | – | Chosen |

## Fuel and policy

| Input | Source | What was done to it | Status |
|---|---|---|---|
| Gas price level | AEO Henry Hub, 2045; the spread is our judgement | Median $5.00/MMBtu, log-normal with sigma 0.43, cut at the 1st and 99th percentiles (1.8-13.6) | Chosen |
| Gas price by zone | AEO baseline case, 2045 regional prices | Fixed difference from Henry Hub, $/MMBtu: New York -1.1, PJM -0.8, New England -0.7, California +0.8, Southwest +1.1; full list in section 3 of the proposal | Chosen |
| Coal, uranium, oil | AEO, 2045 | $2.47, $0.49 and $22.74/MMBtu in every zone, no carbon price | Chosen |
| Tax credits | Sections 48E, 45Y and 45Q as amended July 2025 | Averaged over entry in 2031-2045. Batteries 12.5% off capital cost; carbon capture about $16 per tonne captured; wind and solar none | Chosen |

## Transmission

| Input | Source | What was done to it | Status |
|---|---|---|---|
| Line limits by direction, losses | EPA Platform v6, as in `Inputs_16z_GenX` | None | Chosen |
| Expansion costs | `Inputs_16z_GenX` | Converted to 2025 dollars. Lines 14 and 27, which had no cost, get the other lines' average per MW | Chosen |

## Scenarios and time

| Input | Source | What was done to it | Status |
|---|---|---|---|
| 125 joint scenarios | Drawn from the demand, gas and weather inputs above | Equally likely; each has its own demand by zone, gas price by zone and weather year | Not started |
| Representative weeks | The 15 weather years above | To be picked for each weather year, then checked for peaks and low-wind weeks | Not started |
