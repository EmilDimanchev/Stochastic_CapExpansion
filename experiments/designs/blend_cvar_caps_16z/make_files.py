"""Turn designs.json (make_designs.js) into Summary_BlendCVaR.csv and predictions_BlendCVaR.csv, in this folder.

usage: python make_files.py designs.json outcomes_GridFill.h5        (the outcome file of the run the parents come from)

Repeated designs are merged: their limits are joined, keeping the tightest per quantity. The parents follow the blends, as
portfolios of their own, so parents and blends are solved on the same code. board_estimates.js then fills in the board's estimates.
"""
import sys, os, json, re
import numpy as np, pandas as pd, h5py

HERE = os.path.dirname(os.path.abspath(__file__))
source = json.load(open(sys.argv[1])); designs, investment = source['designs'], source['investment']
text = open(os.path.join(HERE, '..', 'compare_blends.py')).read()
exec(text[text.index('def metrics'):text.index('P = pd.read_csv(PRED)')])    # metrics(): one definition for parents and blends
system = metrics(sys.argv[2])
with h5py.File(sys.argv[2]) as o:
    ids = [x.decode() for x in o['plans/id'][:]]; variables = [x.decode() for x in o['vars/name'][:]]
    prob = o['scenarios/probability'][:]; alpha = float(o['meta/cvar_alpha'][()])
    parents = sorted({p for d in designs if len(d['parents']) > 1 for p in d['parents']}, key=ids.index)
    rows = [ids.index(p) for p in parents]
    X = pd.DataFrame(np.stack([o['plans/x'][r] for r in rows]).astype(float), parents, variables)
    cost = pd.DataFrame(np.stack([o['by_zone/op_cost'][r].astype(float).sum(1) for r in rows]), parents)
def cvar_of(y):
    order = np.argsort(-y); left = np.minimum(prob[order], np.maximum(alpha - np.concatenate([[0], np.cumsum(prob[order])[:-1]]), 0))
    return float(left @ y[order] / alpha)

merged = {}
for d in designs:
    if len(d['parents']) == 1: continue                                     # already evaluated
    weights = [round(w, 8) for w in d['weights']]
    limits = merged.setdefault((tuple(d['parents']), tuple(weights)), {})
    for c, l in zip(d['caps'], d['limits']): limits[c] = min(l, limits.get(c, np.inf))

summary, predictions = [], []
def add(name, parts, weights, limits):
    w = np.array(weights) / sum(weights); parts = list(parts); future_cost = w @ cost.loc[parts].values
    inv = float(w @ [investment[p] for p in parts]); ev = float(future_cost @ prob)
    summary.append({'Index': name, **dict(zip(variables, w @ X.loc[parts].values)), 'Investment_Cost': inv, 'EV_OpCost': ev, 'CVaR_OpCost': cvar_of(future_cost),
                    'Parents': ';'.join(parts), 'Weights': ';'.join(map(str, weights))})
    row = {'Index': name, 'n_parts': len(parts), 'objective': 'min TotalCost', 'caps': ';'.join(limits), 'limits': ';'.join(f'{l:.8g}' for l in limits.values()), 'est_TotalCost': inv + ev}
    for m in system.columns:
        v = system.loc[parts, m]; row.update({'est_' + m: float(w @ v), 'pmin_' + m: v.min(), 'pmax_' + m: v.max()})
    predictions.append(row)
for k, ((parts, weights), limits) in enumerate(merged.items()): add(f'BlendCVaR_{k + 1:03d}', parts, weights, limits)
for p in parents: add(p, [p], [1.0], {})
pd.DataFrame(summary).to_csv(os.path.join(HERE, 'Summary_BlendCVaR.csv'), index=False)
pd.DataFrame(predictions).to_csv(os.path.join(HERE, 'predictions_BlendCVaR.csv'), index=False)
print(len(merged), 'blends and', len(parents), 'parents')
