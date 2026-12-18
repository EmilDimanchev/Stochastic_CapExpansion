"""Compare the re-evaluated blends with their interpolated estimates.

usage: python compare_blends.py predictions_BlendViolation.csv outcomes_GridFill.h5 outcomes_BlendViolation.h5 Summary_BlendViolation_evaluated.csv [out.csv]

predictions_*.csv : written with the blends (estimates = weighted parent values, parent min/max, limits, violations)
outcomes_GridFill.h5 : the parents' outcome file (same inputs and settings as the re-evaluation)
outcomes_BlendViolation.h5 / Summary_BlendViolation.csv : what reevaluate_plans writes for the blends
Metrics are computed exactly as in the export (system values summed over zones; system price = load payment / served demand).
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
         'E_emissions': B['emissions'].sum(2) @ prob}
    for z in range(16):
        F[f'E_price_z{z+1}'] = B['price_avg'][:, :, z] @ prob
        F[f'E_NSE_emergency_z{z+1}'] = B['nse_emergency'][:, :, z] @ prob
    return pd.DataFrame(F, index=ids)

P = pd.read_csv(PRED).set_index('Index')
C = metrics(CH_H5)
S = pd.read_csv(CH_SUM).set_index('Index')
C['TotalCost'] = S['Investment_Cost'] + S['EV_OpCost'] if 'Investment_Cost' in S else np.nan
P = P.loc[P.index.intersection(C.index)]
print(f'{len(P)} blends evaluated')
par = metrics(PAR_H5)
rows = []
for m in [c[4:] for c in P.columns if c.startswith('est_')]:
    if m not in C: continue
    est, tru = P['est_' + m], C.loc[P.index, m]
    sd = par[m].std() if m in par else np.nan
    err = tru - est
    above = tru > est + 1e-6 * np.abs(est).max()
    outside = (tru > P['pmax_' + m] + 1e-6 * np.abs(est).max()) | (tru < P['pmin_' + m] - 1e-6 * np.abs(est).max())
    # blends where this metric's cap is binding: does the child still meet it?
    binding = P['binding_caps'].fillna('').str.split(';').apply(lambda L: m in L)
    rows.append(dict(metric=m, n=len(P), median_err_sd=np.median(err) / sd, q90_abs_err_sd=np.quantile(np.abs(err), .9) / sd,
                     max_err_sd=err.max() / sd, child_above_estimate_pct=100 * above.mean(), outside_parent_range_pct=100 * outside.mean(),
                     n_binding=int(binding.sum()), breaks_binding_cap_pct=100 * above[binding].mean() if binding.any() else np.nan))
    P['true_' + m] = tru
R = pd.DataFrame(rows)
pd.set_option('display.width', 200)
print(R.round(3).to_string(index=False))
print('\nE_NSE_emergency and CVaR_NSE_emergency should never be above the estimate if the NSE ceiling holds (see the note).')
P.to_csv(OUT)
print('per-blend values written to', OUT)
