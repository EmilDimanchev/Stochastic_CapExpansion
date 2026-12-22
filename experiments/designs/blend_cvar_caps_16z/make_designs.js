/* 200 random board designs with bad-year (CVaR) "<=" limits, for evaluation in the full model.
 *
 *   node experiments/designs/blend_cvar_caps_16z/make_designs.js <board folder> designs.json
 *
 * Each design minimizes expected total cost (tolerance 3%, risk weight 0.5) under 1-3 "<=" limits, the first always on a CVaR value.
 * Limits are drawn between the 0.1st and 40th percentile of the evaluated portfolios. Two seeds of 100, as tested on the board on Dec 17, 2026.
 * make_files.py turns the designs into the Summary and predictions files.
 */
'use strict';
const fs = require('fs'), path = require('path');
const [boardFolder, out] = process.argv.slice(2);
if (!out) { console.error('usage: node make_designs.js <board folder> designs.json'); process.exit(1); }
const DK = require(path.resolve(boardFolder, 'designkit.js'));
const read = (...p) => JSON.parse(fs.readFileSync(path.join(boardFolder, ...p), 'utf8'));
const reg = DK.load(Object.assign(read('core_parts', 'base.json'), { metrics: [...read('core_parts', 'metrics_oc.json'), ...read('core_parts', 'metrics_other.json')] }));
for (const z of [1, 5, 9, 15]) for (const m of read('m', `pt.z${z}.json`)) DK.addMetric(reg, m);
DK.setCalibration(reg, read('calib.json'));
const oc = DK.ownValues(reg, DK.E(DK.m('oc')));
DK.addMetric(reg, { name: 'inv', shape: 'port', cls: 'AFF', values: Array.from(reg.score_c, (v, i) => v - oc[i]) });
const cost = { terms: [{ coef: 1, rho: 'E', inner: [{ coef: 1, metric: 'inv' }, { coef: 1, metric: 'oc' }], inner_const: 0, A: null }], const: 0 };

// [file metric, expression, board unit -> file unit]. The first 8 are CVaR values.
const QUANTITIES = [['CVaR_price_sys', DK.CVaR(DK.m('p')), 1], ['CVaR_NSE_emergency', DK.CVaR(DK.m('shed')), 1e3], ['CVaR_NSE_cost', DK.CVaR(DK.m('nsec')), 1e6],
  ['CVaR_emissions', DK.CVaR(DK.m('em')), 1e6], ['CVaR_price_z1', DK.CVaR(DK.m('pt.z1')), 1], ['CVaR_price_z5', DK.CVaR(DK.m('pt.z5')), 1],
  ['CVaR_price_z9', DK.CVaR(DK.m('pt.z9')), 1], ['CVaR_price_z15', DK.CVaR(DK.m('pt.z15')), 1], ['E_price_sys', DK.E(DK.m('p')), 1], ['E_NSE_emergency', DK.E(DK.m('shed')), 1e3]];
const N_CVAR = 8, sorted = QUANTITIES.map(([, e]) => Float64Array.from(DK.ownValues(reg, e)).sort());

const designs = [];
for (const start of [9, 41]) {
  let seed = start; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
  for (let t = 0; t < 100; t++) {
    const limits = [], used = new Set(), n = 1 + Math.floor(rnd() * 3);
    for (let a = 0; a < n; a++) {
      const i = Math.floor(rnd() * (a === 0 ? N_CVAR : QUANTITIES.length));
      if (used.has(i)) continue;
      used.add(i); limits.push({ i, rhs: sorted[i][Math.floor((0.001 + 0.4 * rnd()) * 2610)] });
    }
    const d = DK.solve(reg, { lam: 0.5, tau: 3, pool: null, neighbourhood: null, s_star: null, min_builds: [], logic: [], record: [],
      objective: { kind: 'expr', expr: cost, sense: 'min', ceiling: 'tight' },
      constraints: limits.map(({ i, rhs }) => ({ id: QUANTITIES[i][0], expr: QUANTITIES[i][1], sense: '<=', rhs, mode: 'estimate', enabled: true })) });
    if (d.status !== 'Optimal') throw new Error(`seed ${start}, problem ${t}: ${d.status}`);
    const parents = [], weights = [];
    for (let i = 0; i < reg.N; i++) if (d.w[i] > 1e-7) { parents.push(reg.names[i]); weights.push(d.w[i]); }
    designs.push({ parents, weights, distance: d.dmin, caps: limits.map(({ i }) => QUANTITIES[i][0]), limits: limits.map(({ i, rhs }) => rhs * QUANTITIES[i][2]) });
  }
}
const investment = {};   // $, for every parent
for (const d of designs) for (const n of d.parents) { const i = reg.names.indexOf(n); investment[n] = 1e6 * (reg.score_c[i] - oc[i]); }
fs.writeFileSync(out, JSON.stringify({ designs, investment }));
const sizes = {}; for (const d of designs) sizes[d.parents.length] = (sizes[d.parents.length] || 0) + 1;
console.log(`${designs.length} designs; portfolios per design: ${JSON.stringify(sizes)}; distinct parents ${new Set(designs.flatMap((d) => d.parents)).size}`);
