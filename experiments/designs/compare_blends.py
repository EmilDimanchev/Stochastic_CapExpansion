"""Compare the re-evaluated blends with the board's estimates.

usage: python compare_blends.py predictions_<set>.csv outcomes_GridFill.h5 outcomes_<set>.h5 Summary_<set>.csv [out.csv]

predictions_<set>.csv : est_ (board estimate), interp_ (weighted parent value), parent min/max, caps and limits (board_estimates.js)
outcomes_GridFill.h5 : the parents' outcome file (same inputs and settings as the re-evaluation)
outcomes_<set>.h5 / Summary_<set>.csv : what reevaluate_plans writes for the blends
Metrics are computed exactly as in the export (system values summed over zones; system price = load payment / served demand).
Zonal NSE and NSE hours aren't unique when costs tie, so compare them only if parents and blends were solved on the same code.
"""
import sys, numpy as np, pandas as pd, h5py

PRED, PAR_H5, CH_H5, CH_SUM = sys.argv[1:5]
OUT = sys.argv[5] if len(sys.argv) > 5 else 'blend_errors.csv'

def metrics(path, summary_inv=None):
    o = h5py.File(path, 'r')
    ids = [x.decode() if isinstance(x, bytes) else str(x) for x in o['plans/id'][:]]
    prob = o['scenarios/probability'][:]; alpha = float(o['meta/cvar_alpha'][()]); dem = o['scenarios/demand_mwh'][:]
    B = {k: o['by_zone/' + k][:].astype(np.float64) for k in
         ['op_cost', 'nse_cost', 'nse_emergency', 'nse_voluntary', 'nse_hours', 'load_payment', 'price_avg', 'emissions']}
    def cvar(Y):
        out = np.zeros(Y.shape[0])
        for i, y in enumerate(Y):
            rem, s = alpha, 0.0
            for k in np.argsort(-y):
                t = min(prob[k], rem); s += t * y[k]; rem -= t
                if rem <= 1e-15: break
            out[i] = s / alpha
        return out
    eme = B['nse_emergency'].sum(2)
    served = dem[None] - B['nse_emergency'] - B['nse_voluntary']
    psys = B['load_payment'].sum(2) / served.sum(2)
    F = {'E_NSE_emergency': eme @ prob, 'CVaR_NSE_emergency': cvar(eme), 'E_NSE_cost': B['nse_cost'].sum(2) @ prob,
         'E_NSE_hours_sum': B['nse_hours'].sum(2) @ prob, 'E_price_sys': psys @ prob, 'CVaR_price_sys': cvar(psys),
         'E_emissions': B['emissions'].sum(2) @ prob, 'CVaR_NSE_cost': cvar(B['nse_cost'].sum(2)), 'CVaR_emissions': cvar(B['emissions'].sum(2))}
    for z in range(16):
        F[f'E_price_z{z+1}'] = B['price_avg'][:, :, z] @ prob
        F[f'CVaR_price_z{z+1}'] = cvar(B['price_avg'][:, :, z])
        F[f'E_NSE_emergency_z{z+1}'] = B['nse_emergency'][:, :, z] @ prob
    return pd.DataFrame(F, index=ids)

P = pd.read_csv(PRED).set_index('Index')
C = metrics(CH_H5)
S = pd.read_csv(CH_SUM).set_index('Index')
C['TotalCost'] = S['Investment_Cost'] + S['EV_OpCost'] if 'Investment_Cost' in S else np.nan
P = P.loc[P.index.intersection(C.index)]
P = P[P['n_parts'] > 1]   # a set may also list parents, re-solved for comparison
print(f'{len(P)} blends evaluated')
par = metrics(PAR_H5)
rows = []
for m in [c[4:] for c in P.columns if c.startswith('est_')]:
    if m not in C: continue
    est, interp, tru = P['est_' + m], P['interp_' + m], C.loc[P.index, m]
    sd = par[m].std() if m in par else np.nan
    tol = 1e-6 * np.abs(interp).max()
    err = tru - est
    outside = (tru > P['pmax_' + m] + tol) | (tru < P['pmin_' + m] - tol)
    # blends with a cap on this metric: does the child meet it? (limits are written to 6 digits)
    limit = pd.Series({i: dict(zip(str(c).split(';'), str(l).split(';'))).get(m) for i, c, l in zip(P.index, P['caps'], P['limits'])}).astype(float)
    capped = limit.notna()
    rows.append(dict(metric=m, n=len(P), median_err_pct=100 * np.median(err / np.maximum(np.abs(interp), 1e-9)),
                     interp_median_err_pct=100 * np.median((tru - interp) / np.maximum(np.abs(interp), 1e-9)),
                     median_err_sd=np.median(err) / sd, q90_abs_err_sd=np.quantile(np.abs(err), .9) / sd,
                     above_estimate_pct=100 * (err > tol).mean(), above_interp_pct=100 * (tru > interp + tol).mean(),
                     outside_parent_range_pct=100 * outside.mean(), n_capped=int(capped.sum()),
                     breaks_cap_pct=100 * (tru[capped] > limit[capped] * (1 + 1e-5)).mean() if capped.any() else np.nan))
    P['true_' + m] = tru
R = pd.DataFrame(rows)
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 20)
print(R.round(3).to_string(index=False))
print('\nest = board estimate, interp = weighted parent value. above_interp_pct must be 0 for TotalCost: there interp is a proven ceiling.')
P.to_csv(OUT)
print('per-blend values written to', OUT)
