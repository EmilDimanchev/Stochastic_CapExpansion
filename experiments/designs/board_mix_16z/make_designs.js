/* About 500 random board designs of many kinds, for evaluation in the full model (recalibrating the board's blend corrections
 * on board-style blends).
 *
 *   node experiments/designs/board_mix_16z/make_designs.js <board folder> designs.json [target]
 *
 * <board folder>: designkit.js, calib.json, core_parts/ and m/ with pt.z*, p.z* and ocz.z*.json, all from one board version.
 * target: distinct blends to stop at (default 500).
 *
 * Each design is solved with the board's own engine (DK.solve, confidence pass included), as the board would:
 *   objective   least expected total cost, the cost score at risk weight 0.1-0.9, bad-year total cost, worst-case regret,
 *               or expected emissions; cost tolerance 1-5%
 *   limits      1-3, "<=" or ">=" (">=" only where the board allows it: not on CVaR, not on operating cost), on
 *                 - system outcomes: wholesale price, emergency load shedding, unserved energy, NSE cost, emissions,
 *                   operating cost (expected or CVaR)
 *                 - one zone's wholesale price, average hourly price or operating cost (expected or CVaR)
 *                 - generation, system-wide or in one zone, and the clean share. Wind by zone and hydro are included
 *                   although the board refuses limits on them (NO_LIMIT): their corrections are what needs refitting
 *                 - capacity of a technology family, system-wide or in one zone, and new transmission (exact)
 *               A limit is drawn between the 5th and 60th percentile ("<=") or the 40th and 95th (">=") of the
 *               portfolios within the cost tolerance, so most of them bind.
 * Designs whose limits leave no feasible blend are skipped and counted. Designs that pick one evaluated portfolio are kept in
 * designs.json but are not blends. make_files.py merges repeated blends.
 */
'use strict';
const fs = require('fs'), path = require('path');
const [boardFolder, out, targetArg] = process.argv.slice(2);
if (!out) { console.error('usage: node make_designs.js <board folder> designs.json [target]'); process.exit(1); }
const TARGET = +(targetArg || 500), MAX_TRIES = 6 * TARGET;
const DK = require(path.resolve(boardFolder, 'designkit.js'));
const read = (...p) => JSON.parse(fs.readFileSync(path.join(boardFolder, ...p), 'utf8'));

// ---------------------------------------------------------------- the board's registry
const base = read('core_parts', 'base.json');
const reg = DK.load(Object.assign({}, base, { metrics: [...read('core_parts', 'metrics_oc.json'), ...read('core_parts', 'metrics_other.json')] }));
const ZONES = 16;
for (const q of ['pt', 'p', 'ocz']) for (let z = 1; z <= ZONES; z++) for (const m of read('m', `${q}.z${z}.json`)) DK.addMetric(reg, m);
// Investment and regret as index.html defines them (buildMetrics)
DK.addMetric(reg, { name: 'inv', shape: 'cap', cls: 'AFF', terms: base.cols.map((c, j) => [j, c.cap + c.fom]), h0: base.inv_h0 });
DK.addMetric(reg, { name: 'regret', shape: 'fut', cls: 'VEX', derived: 'regret' });
// Capacity by technology family (GW), system-wide and by zone, as index.html's cap.<family>[.z<k>]; new transmission as cap.line
const FAMILIES = { gascc: ['Gas CC existing', 'Gas CC new'], gasct: ['Gas CT existing', 'Gas CT new', 'Gas ST existing'], oil: ['Oil existing'],
  nuclear: ['Nuclear existing'], wind: ['Wind T1', 'Wind T2', 'Wind T3', 'Wind existing', 'Offshore existing', 'Offshore fixed', 'Offshore floating'],
  solar: ['Solar T1', 'Solar T2', 'Solar T3', 'Solar existing', 'Distributed'], battery: ['Battery', 'Battery existing'] };
const CAPACITY = [];
function addCapacity(name, pick) {
  const terms = [], h0 = base.fixed.filter((f) => pick(f.res, +f.zone.slice(1))).reduce((s, f) => s + f.gw, 0);
  base.cols.forEach((c, j) => { if (c.res !== 'Line' && pick(c.res, +c.zone.slice(1))) terms.push([j, 1]); });
  if (!terms.length) return;                                   // the same in every portfolio: a limit can't shape a design
  DK.addMetric(reg, { name, shape: 'cap', cls: 'AFF', terms, h0 });
  CAPACITY.push(name);
}
for (const [f, res] of Object.entries(FAMILIES)) {
  addCapacity(`cap.${f}`, (r) => res.includes(r));
  for (let z = 1; z <= ZONES; z++) addCapacity(`cap.${f}.z${z}`, (r, rz) => rz === z && res.includes(r));
}
DK.addMetric(reg, { name: 'cap.line', shape: 'cap', cls: 'AFF', terms: base.cols.flatMap((c, j) => (c.res === 'Line' ? [[j, 1]] : [])), h0: 0 });
CAPACITY.push('cap.line');
DK.setCalibration(reg, read('calib.json'));

// ---------------------------------------------------------------- what a design can be
const total = DK.add(DK.m('inv'), DK.m('oc'));
const OBJECTIVES = [                                          // [key, weight]
  ['ev', 0.25], ['score', 0.30], ['cv', 0.10], ['regret', 0.15], ['em', 0.20]];
const RISK_WEIGHTS = [0.1, 0.3, 0.5, 0.7, 0.9];
function objectiveOf(key, lam) {                              // as index.html's objectiveFor
  const expr = { score: DK.add(DK.scale(DK.E(total), 1 - lam), DK.scale(DK.CVaR(total), lam)), ev: DK.E(total), cv: DK.CVaR(total),
    em: DK.E(DK.m('em')), regret: DK.MAX(DK.m('regret')) }[key];
  return { kind: 'expr', expr, sense: 'min', ceiling: 'tight', tiebreak: key !== 'score' };
}
const zonesOf = (prefix) => Object.keys(reg.metrics).filter((n) => n.startsWith(prefix + '.z'));
const GEN_FAMILIES = ['gascc', 'gasct', 'oil', 'coal', 'nuclear', 'wind', 'solar', 'hydro'];
// [group, weight, list of quantities]; a quantity is [metric, aggregator or null, senses allowed, mode]
const both = ['<=', '>='], below = ['<='];
const GROUPS = [
  ['system', 0.25, ['p', 'shed', 'ens', 'nsec', 'em'].flatMap((m) => [[m, 'E', both, 'estimate'], [m, 'CVaR', below, 'estimate']])
    .concat([['oc', 'E', below, 'guaranteed'], ['oc', 'CVaR', below, 'guaranteed']])],
  ['zonal', 0.25, ['p', 'pt', 'ocz'].flatMap((q) => zonesOf(q).flatMap((m) => [[m, 'E', both, 'estimate'], [m, 'CVaR', below, 'estimate']]))],
  ['generation', 0.15, ['cleansh', ...GEN_FAMILIES.map((f) => `gen.${f}`)].map((m) => [m, null, both, 'estimate'])],
  ['generation by zone', 0.10, GEN_FAMILIES.filter((f) => f !== 'wind' && f !== 'hydro').flatMap((f) => zonesOf(`gen.${f}`)).map((m) => [m, null, both, 'estimate'])],
  ['wind and hydro by zone', 0.10, [...zonesOf('gen.wind'), ...zonesOf('gen.hydro')].map((m) => [m, null, both, 'estimate'])],
  ['capacity', 0.15, CAPACITY.map((m) => [m, null, both, 'guaranteed'])],
];
const exprOf = (m, rho) => (rho === 'E' ? DK.E(DK.m(m)) : rho === 'CVaR' ? DK.CVaR(DK.m(m)) : DK.m(m));
const idOf = (m, rho) => (rho ? `${rho}(${m})` : m);

// Each quantity's own value at every portfolio, computed once
const ownCache = new Map();
function own(m, rho) {
  const k = idOf(m, rho);
  if (!ownCache.has(k)) ownCache.set(k, DK.ownValues(reg, exprOf(m, rho)));
  return ownCache.get(k);
}
// Portfolios within the cost tolerance (the board's seed set with no limits)
const poolCache = new Map();
function pool(lam, tau) {
  const k = lam + '/' + tau;
  if (!poolCache.has(k)) poolCache.set(k, DK.seeds(reg, { lam, tau, constraints: [], objective: null }).S);
  return poolCache.get(k);
}
function quantile(values, S, u) {
  const v = Float64Array.from(S, (i) => values[i]).sort();
  return v[Math.min(v.length - 1, Math.floor(u * v.length))];
}

// ---------------------------------------------------------------- random designs
let seed = 20261217;
const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const pickWeighted = (items) => { let u = rnd() * items.reduce((s, it) => s + it[1], 0); for (const it of items) if ((u -= it[1]) <= 0) return it; return items[items.length - 1]; };
const pickOne = (list) => list[Math.floor(rnd() * list.length)];

const designs = [], seen = new Set(), skipped = {};
const t0 = Date.now();
for (let t = 0; t < MAX_TRIES && seen.size < TARGET; t++) {
  const [objKey] = pickWeighted(OBJECTIVES);
  const lam = objKey === 'score' ? pickOne(RISK_WEIGHTS) : 0.5, tau = 1 + Math.floor(rnd() * 5);
  const S = pool(lam, tau), n = 1 + Math.floor(rnd() * 3), limits = [], used = new Set();
  for (let a = 0; a < n; a++) {
    const [group, , quantities] = pickWeighted(GROUPS), [m, rho, senses, mode] = pickOne(quantities), sense = pickOne(senses);
    if (used.has(idOf(m, rho))) continue;
    const u = sense === '<=' ? 0.05 + 0.55 * rnd() : 0.40 + 0.55 * rnd(), rhs = quantile(own(m, rho), S, u);
    used.add(idOf(m, rho));
    limits.push({ group, metric: m, rho, sense, mode, rhs, quantile: u });
  }
  const spec = { lam, tau, pool: null, neighbourhood: null, s_star: null, min_builds: [], logic: [], record: [], objective: objectiveOf(objKey, lam),
    constraints: limits.map((l, q) => ({ id: `L${q + 1}`, expr: exprOf(l.metric, l.rho), sense: l.sense, rhs: l.rhs, mode: l.mode, enabled: true })) };
  let d;
  try { d = DK.solve(reg, spec); } catch (err) { skipped[err.message.slice(0, 80)] = (skipped[err.message.slice(0, 80)] || 0) + 1; continue; }
  if (d.status !== 'Optimal') { skipped[d.status] = (skipped[d.status] || 0) + 1; continue; }
  const parents = [], weights = [];
  for (let i = 0; i < reg.N; i++) if (d.w[i] > 1e-7) { parents.push(reg.names[i]); weights.push(d.w[i]); }
  const key = parents.join(';') + '|' + weights.map((w) => w.toFixed(6)).join(';');
  if (parents.length > 1) seen.add(key);
  designs.push({ objective: objKey, lam, tau, parents, weights, distance: d.dmin,
    confidence_met: d.confidence ? d.confidence.met !== false : null, limits,
    estimates: limits.map((l, q) => { const e = d.certificate && d.certificate[`L${q + 1}`]; return e ? { est: e.est, band: e.band, status: e.status } : null; }) });
  if (designs.length % 50 === 0) console.log(`${designs.length} designs, ${seen.size} distinct blends, ${((Date.now() - t0) / 1000).toFixed(0)} s`);
}

const investment = {};   // $ per year, for every parent: the board's own investment metric (inv, $M/yr)
const inv = DK.portValues(reg, 'inv');
for (const d of designs) for (const n of d.parents) investment[n] = 1e6 * inv[reg.names.indexOf(n)];
fs.writeFileSync(out, JSON.stringify({ board: { designkit: 'designkit.js', N: reg.N }, designs, investment }));

const count = (f) => designs.reduce((o, d) => { const k = f(d); o[k] = (o[k] || 0) + 1; return o; }, {});
const blends = designs.filter((d) => d.parents.length > 1);
console.log(`${designs.length} designs solved in ${((Date.now() - t0) / 1000).toFixed(0)} s; ${blends.length} blends, ${seen.size} distinct; skipped ${JSON.stringify(skipped)}`);
console.log('parts per design', JSON.stringify(count((d) => d.parents.length)));
console.log('objectives', JSON.stringify(count((d) => d.objective + (d.objective === 'score' ? d.lam : ''))));
console.log('limits per design', JSON.stringify(count((d) => d.limits.length)));
const lim = designs.flatMap((d) => d.limits);
console.log('limit groups', JSON.stringify(lim.reduce((o, l) => { const k = `${l.group} ${l.rho || ''}${l.sense}`; o[k] = (o[k] || 0) + 1; return o; }, {})));
console.log(`distance to nearest parent (GW): median ${blends.map((d) => d.distance).sort((a, b) => a - b)[blends.length >> 1].toFixed(1)}; distinct parents ${new Set(blends.flatMap((d) => d.parents)).size}`);
