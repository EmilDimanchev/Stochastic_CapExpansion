"""Turn designs.json (make_designs.js) into Summary_BoardMix.csv and predictions_BoardMix.csv, in this folder.

usage: python make_files.py designs.json outcomes_GridFill.h5        (the outcome file of the run the parents come from)

Same layout as blend_cvar_caps_16z, so reevaluate_plans_della, board_estimates.js and compare_blends.py read them unchanged.
Repeated blends are merged: their limits are joined, keeping the tightest per quantity and direction. The parents follow the
blends, as portfolios of their own, so parents and blends are solved on the same code.

Limits in predictions_BoardMix.csv:
  caps, limits         "<=" limits on quantities compare_blends.py computes, in file units (it checks these for breaks)
  floors, floor_limits ">=" limits on those quantities, in file units (compare_blends.py doesn't check these)
  board_limits         every limit, as "<sense> <board quantity> <limit>" in board units, e.g. ">= E(p.z5) 31.2" or "<= gen.wind.z3 40.1"
The design itself (objective, risk weight, tolerance, distance to the nearest parent) is in objective, lam, tau and distance.
"""
import sys, os, json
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

# Board quantity -> (file metric without its E_/CVaR_ prefix, board unit -> file unit), where compare_blends.py has one
FILE_METRIC = {'p': ('price_sys', 1), 'shed': ('NSE_emergency', 1e3), 'nsec': ('NSE_cost', 1e6), 'em': ('emissions', 1e6),
               **{f'pt.z{z}': (f'price_z{z}', 1) for z in range(1, 17)}}
def file_metric(limit):
    if limit['rho'] not in ('E', 'CVaR') or limit['metric'] not in FILE_METRIC: return None
    name, factor = FILE_METRIC[limit['metric']]
    return f"{limit['rho']}_{name}", factor
def board_id(limit): return f"{limit['rho']}({limit['metric']})" if limit['rho'] else limit['metric']
def objective_text(d): return f"min {d['objective']}" + (f" lam={d['lam']}" if d['objective'] == 'score' else '') + f" tau={d['tau']}"

merged = {}
for d in designs:
    if len(d['parents']) == 1: continue                                     # already evaluated
    weights = [round(w, 8) for w in d['weights']]
    entry = merged.setdefault((tuple(d['parents']), tuple(weights)), {'designs': [], 'limits': {}})
    entry['designs'].append(d)
    for l in d['limits']:
        k = (board_id(l), l['sense']); old = entry['limits'].get(k)
        tighter = old is None or (l['rhs'] < old['rhs'] if l['sense'] == '<=' else l['rhs'] > old['rhs'])
        if tighter: entry['limits'][k] = l

summary, predictions = [], []
def add(name, parts, weights, entry):
    w = np.array(weights) / sum(weights); parts = list(parts); future_cost = w @ cost.loc[parts].values
    inv = float(w @ [investment[p] for p in parts]); ev = float(future_cost @ prob)
    summary.append({'Index': name, **dict(zip(variables, w @ X.loc[parts].values)), 'Investment_Cost': inv, 'EV_OpCost': ev, 'CVaR_OpCost': cvar_of(future_cost),
                    'Parents': ';'.join(parts), 'Weights': ';'.join(map(str, weights))})
    limits = list(entry['limits'].values()) if entry else []
    def file_limits(sense):
        out = {}
        for l in limits:
            fm = file_metric(l)
            if l['sense'] == sense and fm: out[fm[0]] = l['rhs'] * fm[1]
        return out
    caps, floors, first = file_limits('<='), file_limits('>='), entry['designs'][0] if entry else None
    row = {'Index': name, 'n_parts': len(parts),
           'objective': ' / '.join(sorted({objective_text(d) for d in entry['designs']})) if entry else '',
           'lam': first['lam'] if first else np.nan, 'tau': first['tau'] if first else np.nan, 'distance': first['distance'] if first else 0.0,
           'caps': ';'.join(caps), 'limits': ';'.join(f'{v:.8g}' for v in caps.values()),
           'floors': ';'.join(floors), 'floor_limits': ';'.join(f'{v:.8g}' for v in floors.values()),
           'board_limits': ';'.join(f"{l['sense']} {board_id(l)} {l['rhs']:.8g}" for l in limits),
           'est_TotalCost': inv + ev}
    for m in system.columns:
        v = system.loc[parts, m]; row.update({'est_' + m: float(w @ v), 'pmin_' + m: v.min(), 'pmax_' + m: v.max()})
    predictions.append(row)
for k, ((parts, weights), entry) in enumerate(merged.items()): add(f'BoardMix_{k + 1:03d}', parts, weights, entry)
for p in parents: add(p, [p], [1.0], None)
pd.DataFrame(summary).to_csv(os.path.join(HERE, 'Summary_BoardMix.csv'), index=False)
pd.DataFrame(predictions).to_csv(os.path.join(HERE, 'predictions_BoardMix.csv'), index=False)
parts = {int(k): int(v) for k, v in pd.Series([len(p) for p, _ in merged]).value_counts().sort_index().items()}
print(len(merged), 'blends and', len(parents), 'parents;', 'blends by number of parts:', parts)
