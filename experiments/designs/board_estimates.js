/* Fill a blend set's files with the planner board's estimates.
 *
 *   node experiments/designs/board_estimates.js <board folder> <blend set folder>
 *
 * Runs the board's own engine (designkit.js), so a blend gets the numbers the board would show for it:
 *   - operating cost (expected and CVaR): between the proven floor (cost planes) and the proven ceiling (blended parent
 *     costs), at the fraction calibrated on the GridFill blends;
 *   - every other quantity: blended parent value minus the bias calibrated on the board's calibration blends (GridFill's, and the
 *     board-style blends in cal/ for the quantities calibration_rule in calib.json assigns them). What the bias follows is the
 *     board version's own rule: from Dec 21, 2026 the gap between the blended operating cost and its proven floor for most
 *     quantities, before that the distance to the nearest parent. CVaR is taken after blending the parents future by future.
 * The sum of NSE hours over zones isn't a board quantity; its bias is fitted here the same way (median error).
 *
 * Board folder: designkit.js, calib.json, cal/ (if the board has it), m/ (pt.z*.json) and core_parts/ (base.json, metrics_oc.json, metrics_other.json), all from one
 * board version. It must hold the run the blends' parents come from.
 *
 * Rewrites, in the blend set folder:
 *   Summary_*.csv      EV_OpCost and CVaR_OpCost are the estimates; the ceilings move to EV_OpCost_Ceiling and CVaR_OpCost_Ceiling
 *   predictions_*.csv  est_<metric> is the estimate; the weighted parent value moves to interp_<metric> (for TotalCost, the proven ceiling)
 * Running it again changes nothing.
 */
'use strict';
const fs = require('fs'), path = require('path');
const [boardFolder, setFolder] = process.argv.slice(2);
if (!setFolder) { console.error('usage: node board_estimates.js <board folder> <blend set folder>'); process.exit(1); }
const DK = require(path.resolve(boardFolder, 'designkit.js'));
const readJSON = (...p) => JSON.parse(fs.readFileSync(path.join(boardFolder, ...p), 'utf8'));

// ---------------------------------------------------------------- CSV (quoted fields, no line breaks inside a field)
function parseCSV(file) {
  const split = (line) => Array.from(line.matchAll(/(?:^|,)(?:"((?:[^"]|"")*)"|([^,]*))/g), (m) => (m[1] != null ? m[1].replace(/""/g, '"') : m[2]));
  const [header, ...rows] = fs.readFileSync(file, 'utf8').trim().split(/\r?\n/).map(split);
  rows.forEach((r, i) => { if (r.length !== header.length) throw new Error(`${file}: row ${i + 2} has ${r.length} fields, not ${header.length}`); });
  return { header, rows: rows.map((r) => Object.fromEntries(header.map((h, j) => [h, r[j]]))) };
}
function writeCSV(file, { header, rows }) {
  const quote = (v) => (/[",]/.test(v) ? '"' + String(v).replace(/"/g, '""') + '"' : String(v));
  fs.writeFileSync(file, [header, ...rows.map((r) => header.map((h) => r[h]))].map((r) => r.map(quote).join(',')).join('\n') + '\n');
}
/** Keep a column's values under a new name placed right after it; does nothing if the new name already exists. */
function keepAs(table, column, kept) {
  if (table.header.includes(kept)) return;
  table.header.splice(table.header.indexOf(column) + 1, 0, kept);
  for (const r of table.rows) r[kept] = r[column];
}
function findFile(prefix) {
  const f = fs.readdirSync(setFolder).filter((n) => n.startsWith(prefix) && n.endsWith('.csv'));
  if (f.length !== 1) throw new Error(`expected one ${prefix}*.csv in ${setFolder}, found ${f.length}`);
  return path.join(setFolder, f[0]);
}

// ---------------------------------------------------------------- the board
const base = readJSON('core_parts', 'base.json'), calib = readJSON('calib.json');
const reg = DK.load(Object.assign(base, { metrics: [...readJSON('core_parts', 'metrics_oc.json'), ...readJSON('core_parts', 'metrics_other.json')] }));
for (let z = 1; z <= 16; z++) for (const m of readJSON('m', `pt.z${z}.json`)) DK.addMetric(reg, m);   // zonal prices by future, for their CVaR
// board-style calibration rows, as the board loads them; without them this would use GridFill's blends only and differ from the board
const rows = fs.existsSync(path.join(boardFolder, 'cal', 'rows.json')) ? readJSON('cal', 'rows.json') : null;
DK.setCalibration(reg, calib, rows);
if (rows) for (let z = 1; z <= 16; z++) DK.addCalibrationValues(reg, `pt.z${z}`, readJSON('cal', `pt.z${z}.json`).values);
const portfolio = new Map(reg.names.map((n, i) => [n, i]));

// Board units to file units ($, MWh, t)
const MILLION = 1e6, GWH = 1e3;
const SYSTEM = {                                     // file metric: [expression, factor]
  E_NSE_emergency: [DK.E(DK.m('shed')), GWH], CVaR_NSE_emergency: [DK.CVaR(DK.m('shed')), GWH], E_NSE_cost: [DK.E(DK.m('nsec')), MILLION],
  E_price_sys: [DK.E(DK.m('p')), 1], CVaR_price_sys: [DK.CVaR(DK.m('p')), 1], E_emissions: [DK.E(DK.m('em')), MILLION],
  CVaR_NSE_cost: [DK.CVaR(DK.m('nsec')), MILLION], CVaR_emissions: [DK.CVaR(DK.m('em')), MILLION],
};
for (let z = 1; z <= 16; z++) SYSTEM[`CVaR_price_z${z}`] = [DK.CVaR(DK.m(`pt.z${z}`)), 1];
// Expected zonal values (N x 16), with the board's bias per zone. As on the board, NSE estimates stop at zero.
const zonal = (name) => ({ v: DK.decode(base.zonal_exp[name].values, 'f4'), beta: base.zonal_exp[name].beta, slope: (calib.zonal_slope || {})[name], by: (calib.zonal_by || {})[name] || 'd' });
const biasOf = (q, z, features) => (q.slope ? q.slope[z] * features[q.by] : q.beta[z]);
/** What a bias can follow: d, the distance (GW) to the nearest parent; gE and gB, the cut gaps (boards from Dec 21, 2026). */
const featuresOf = (w) => (DK.blendFeatures ? DK.blendFeatures(reg, w) : { d: DK.blendDistance(reg, w) });
const priceZ = zonal('pt'), shedZ = zonal('shed'), hoursZ = zonal('shedh');
const ZONES = 16;
const blendOf = (values, parts) => parts.reduce((s, [i, w]) => s + w * values(i), 0);

const hoursSum = (i) => { let s = 0; for (let z = 0; z < ZONES; z++) s += hoursZ.v[i * ZONES + z]; return s; };
const hoursErrors = calib.child.map((c, g) => blendOf(hoursSum, calib.parents[g].map((i, q) => [i, calib.weights[g][q]])) - hoursSum(c)).sort((a, b) => a - b);
const hoursBias = hoursErrors[hoursErrors.length >> 1];   // the median, as in the engine's fitBand

/** parts: [portfolio index, weight]; returns file metric -> [board estimate, weighted parent value (checked against the file)]. */
function zonalEstimates(parts, features) {
  const bias = parts.length > 1 ? 1 : 0, out = {};
  for (let z = 0; z < ZONES; z++) {
    const price = blendOf((i) => priceZ.v[i * ZONES + z], parts), shed = blendOf((i) => shedZ.v[i * ZONES + z], parts);
    out[`E_price_z${z + 1}`] = [price - bias * biasOf(priceZ, z, features), price];
    out[`E_NSE_emergency_z${z + 1}`] = [GWH * Math.max(0, shed - bias * biasOf(shedZ, z, features)), GWH * shed];
  }
  const hours = blendOf(hoursSum, parts);
  out.E_NSE_hours_sum = [Math.max(0, hours - bias * hoursBias), hours];
  return out;
}

// ---------------------------------------------------------------- fill the files
const summaryFile = findFile('Summary_'), predictionFile = findFile('predictions_');
const summary = parseCSV(summaryFile), predictions = parseCSV(predictionFile);
const rowOf = new Map(predictions.rows.map((r) => [r.Index, r]));
keepAs(summary, 'EV_OpCost', 'EV_OpCost_Ceiling'); keepAs(summary, 'CVaR_OpCost', 'CVaR_OpCost_Ceiling');
const metrics = predictions.header.filter((h) => h.startsWith('est_')).map((h) => h.slice(4));
for (const m of metrics) keepAs(predictions, 'est_' + m, 'interp_' + m);

let mismatch = 0;                                    // largest relative difference between this board's parents and the files' own
const check = (board, file) => { mismatch = Math.max(mismatch, Math.abs(board - file) / Math.max(1, Math.abs(file))); };
for (const s of summary.rows) {
  const p = rowOf.get(s.Index), names = s.Parents.split(';'), raw = s.Weights.split(';').map(Number), total = raw.reduce((a, b) => a + b, 0);
  if (!p) throw new Error(`${s.Index} has no row in ${predictionFile}`);
  const parts = names.map((n, q) => { if (!portfolio.has(n)) throw new Error(`${s.Index}: parent ${n} isn't on the board`); return [portfolio.get(n), raw[q] / total]; });
  const w = new Float64Array(reg.N); for (const [i, v] of parts) w[i] += v;

  const ev = DK.evaluateExpr(reg, DK.E(DK.m('oc')), w), cvar = DK.evaluateExpr(reg, DK.CVaR(DK.m('oc')), w);
  check(ev.hi * MILLION, +s.EV_OpCost_Ceiling);
  s.EV_OpCost = ev.est * MILLION; s.CVaR_OpCost = cvar.est * MILLION;

  const estimates = zonalEstimates(parts, featuresOf(w));
  for (const m in estimates) if (('interp_' + m) in p) check(estimates[m][1], +p['interp_' + m]);
  for (const m in SYSTEM) estimates[m] = [DK.evaluateExpr(reg, SYSTEM[m][0], w).est * SYSTEM[m][1]];
  estimates.TotalCost = [+s.Investment_Cost + s.EV_OpCost];
  for (const m of metrics) { if (!estimates[m]) throw new Error(`no board estimate for ${m}`); p['est_' + m] = estimates[m][0]; }
}
if (mismatch > 1e-3) throw new Error(`parent values differ from the files' by up to ${(100 * mismatch).toFixed(2)}%: this board holds another run`);
writeCSV(summaryFile, summary); writeCSV(predictionFile, predictions);
console.log(`${summary.rows.length} blends, ${metrics.length} metrics; parents match the board within ${(100 * mismatch).toFixed(4)}%; summed NSE-hours bias ${hoursBias.toFixed(2)} h`);
