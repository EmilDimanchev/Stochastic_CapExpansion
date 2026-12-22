"""
Independent check of an outcome file, read the way the dashboard's data step would read it.

Usage:
  python3 tests/check_outcomes_h5py.py outputs/Test_gf_1/Summary/outcomes_pareto.h5 \
      outputs/Test_gf_1/Summary/Summary_pareto.csv

It shares no code with src/results/Write_outcomes.jl, so a wrong plan order, scenario order or
array orientation in the file makes it fail. Expected values and investment cost, rebuilt from the
file, are compared with the Summary CSV. Operating costs are only reported for plans from Benders
solves: their Summary cost is the last iterate's estimate, not a solve at the reported capacity.
"""

import sys

import h5py
import numpy as np
import pandas as pd


def text(values):
    """h5py returns strings as bytes; decode them."""
    return [v.decode() if isinstance(v, bytes) else v for v in values]


def close(a, b, tolerance=1e-4):
    """Largest relative difference, checked against the tolerance."""
    worst = (np.abs(a - b) / np.maximum(np.abs(b), 1.0)).max()
    assert worst < tolerance, f"relative difference {worst:.2e}"
    return worst


def main(outcome_path, summary_path):
    summary = pd.read_csv(summary_path).set_index("Index")
    with h5py.File(outcome_path, "r") as f:
        ids = text(f["plans/id"][()])
        x = f["plans/x"][()]
        names = text(f["vars/name"][()])
        variable_zone = np.array(text(f["vars/zone"][()]))
        cost_per_mw = f["vars/investment_cost_per_mw"][()]
        p = f["scenarios/probability"][()]
        by_zone = {m: f["by_zone"][m][()].astype(np.float64) for m in f["by_zone"]}
        expected = {m: f["expected"][m][()].astype(np.float64) for m in f["expected"]}
        demand = f["scenarios/demand_mwh"][()]
        n_generators = len(f["generation/resource"])
        generation = f["generation/expected"][()]

    N, S, Z = by_zone["op_cost"].shape
    assert (N, S, Z) == (len(ids), len(p), demand.shape[1]), f"by_zone has shape {(N, S, Z)}"
    assert abs(p.sum() - 1) < 1e-9
    assert generation.shape == (N, n_generators)
    assert sorted(ids) == sorted(summary.index.astype(str)), "plans don't match the Summary"
    summary.index = summary.index.astype(str)
    summary = summary.loc[ids]

    print(f"{N} plans x {S} scenarios x {Z} zones, {len(by_zone)} metrics")
    print(f"capacities vs Summary:         {close(x, summary[names].to_numpy()):.1e}")
    print(f"investment cost vs Summary:    {close(x @ cost_per_mw, summary.Investment_Cost.to_numpy()):.1e}")
    for m, values in by_zone.items():
        close(np.einsum("nsz,s->nz", values, p), expected[m])
    for column, metric in [("Cost_by_zone_baseZone", "op_cost"), ("CO2_by_zone_baseZone", "emissions"), ("Price_by_zone_baseZone", "price_avg")]:
        worst = max(close(expected[metric][:, z], summary[f"{column}{z + 1}"].to_numpy()) for z in range(Z))
        print(f"{metric} by zone vs Summary:".ljust(31) + f"{worst:.1e}")
    solved = np.array([i.startswith("GridFill_") for i in ids])
    total = expected["op_cost"].sum(axis=1)
    if solved.any():
        print(f"op cost vs Summary, GridFill:  {close(total[solved], summary.EV_OpCost.to_numpy()[solved]):.1e}")
    if (~solved).any():
        gap = np.abs(total - summary.EV_OpCost.to_numpy())[~solved] / total[~solved]
        print(f"op cost vs Summary, Benders:   {gap.max():.1e} (reported only)")

    unserved = by_zone["nse_emergency"] + by_zone["nse_voluntary"]
    assert (unserved <= demand[None] * (1 + 1e-6)).all(), "more energy unserved than demanded"
    assert (by_zone["nse_cost"] + by_zone["crm_slack_cost"] <= by_zone["op_cost"] * (1 + 1e-5) + 1).all(), "parts exceed op_cost"
    imports = by_zone["net_imports"]
    # Zones together receive what they send minus line losses, so the sum is never above 0
    total, traded = imports.sum(axis=2), np.abs(imports).sum(axis=2)
    assert (total <= 1e-4 * traded + 1).all(), "net imports add up to more than was sent"
    assert len(set(variable_zone)) >= Z
    print("PASSED")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
