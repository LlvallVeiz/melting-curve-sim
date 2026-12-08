/**
 * Command-line interface for melting-curve-sim.
 *
 * Subcommands:
 *   tm SEQ                 Nearest-neighbor Tm + simple-method comparison
 *   curve SEQ              Melting curve CSV + Tm / -dF/dT peak summary
 *   batch FILE.fasta       Analyze every FASTA record (CSV or JSON)
 *   compare SEQ [SEQ...]   Side-by-side method comparison table
 *
 * Shared buffer options (all subcommands):
 *   --na-mM, --k-mM, --tris-mM, --mg-mM, --dntp-mM, --ct-nM
 * (Ct is the TOTAL strand concentration; see README for conventions.)
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { analyzeBatch, analyzeSequence } from './analyze.js';
import { parseFasta } from './fasta.js';
import { fmt, round, toCsv, toTextTable } from './format.js';
import { normalizeSequence } from './sequence.js';

export const USAGE = `melting-curve-sim - DNA melting temperature and melting-curve simulator

Usage:
  melting-curve-sim tm SEQ [options]
  melting-curve-sim curve SEQ [options]
  melting-curve-sim batch FILE.fasta [options]
  melting-curve-sim compare SEQ [SEQ...] [options]
  melting-curve-sim help

Buffer options:
  --na-mM N      Na+ concentration in mM (default 50)
  --k-mM N       K+ concentration in mM (default 0)
  --tris-mM N    Tris concentration in mM (default 0)
  --mg-mM N      Mg2+ concentration in mM (default 0)
  --dntp-mM N    dNTP concentration in mM (default 0)
  --ct-nM N      Total strand concentration Ct in nM (default 250)

Output options:
  --json               JSON output (tm, compare, batch)
  --format csv|json    Batch output format (default csv)
  --out FILE           Write CSV/output to FILE instead of stdout

Curve options:
  --from C         Start temperature (default 20)
  --to C           End temperature (default 100)
  --step C         Temperature step (default 0.5)
  --mode MODE      auto | two-state | domain (default auto)
  --domain-size N  Domain length in bases for domain mode (default 60)
`;

const NUMERIC_OPTIONS = {
  '--na-mM': 'naMm',
  '--k-mM': 'kMm',
  '--tris-mM': 'trisMm',
  '--mg-mM': 'mgMm',
  '--dntp-mM': 'dntpMm',
  '--ct-nM': 'ctNm',
  '--from': 'fromC',
  '--to': 'toC',
  '--step': 'stepC',
  '--domain-size': 'domainSize',
};

/**
 * Parse CLI arguments after the subcommand.
 * @param {string[]} args Raw arguments.
 * @returns {{positional: string[], options: object}} Parsed result.
 * @throws {RangeError} On unknown options or missing/invalid values.
 */
export function parseArgs(args) {
  const positional = [];
  const options = { conditions: {} };
  for (let i = 0; i < args.length; i += 1) {
    const arg = args[i];
    if (!arg.startsWith('--')) {
      positional.push(arg);
      continue;
    }
    if (arg === '--json') {
      options.json = true;
      continue;
    }
    if (arg === '--format' || arg === '--out' || arg === '--mode') {
      const value = args[i + 1];
      if (value === undefined) throw new RangeError(`Option ${arg} needs a value`);
      i += 1;
      if (arg === '--format') options.format = value;
      if (arg === '--out') options.out = value;
      if (arg === '--mode') options.mode = value;
      continue;
    }
    const key = NUMERIC_OPTIONS[arg];
    if (key) {
      const raw = args[i + 1];
      if (raw === undefined) throw new RangeError(`Option ${arg} needs a numeric value`);
      const value = Number(raw);
      if (!Number.isFinite(value)) throw new RangeError(`Option ${arg} needs a numeric value, got "${raw}"`);
      i += 1;
      if (['naMm', 'kMm', 'trisMm', 'mgMm', 'dntpMm', 'ctNm'].includes(key)) {
        options.conditions[key] = value;
      } else {
        options[key] = value;
      }
      continue;
    }
    throw new RangeError(`Unknown option "${arg}"`);
  }
  return { positional, options };
}

/**
 * Format the human-readable tm report.
 * @param {object} a Analysis result from analyzeSequence.
 * @returns {string} Report text.
 */
function formatTmReport(a) {
  const lines = [
    `Sequence:            ${a.sequence}`,
    `Length:              ${a.length} nt`,
    `GC content:          ${fmt(a.gcPercent)}% (A=${a.counts.A} C=${a.counts.C} G=${a.counts.G} T=${a.counts.T})`,
    `Self-complementary:  ${a.selfComplementary ? 'yes' : 'no'}`,
    `Na-equivalent:       ${fmt(a.naEqMm, 3)} mM (von Ahsen 2001)`,
    `Ct (total strands):  ${a.conditions.ctNm} nM`,
    '',
    'Nearest-neighbor (SantaLucia 1998 unified):',
    `  dH:                ${fmt(a.nearestNeighbor.dHKcalPerMol, 3)} kcal/mol`,
    `  dS (1 M NaCl):     ${fmt(a.nearestNeighbor.dSCalPerMolK, 3)} cal/(mol*K)`,
    `  dS (salt-corr.):   ${fmt(a.nearestNeighbor.dSSaltCalPerMolK, 3)} cal/(mol*K)`,
    `  dG37 (salt-corr.): ${fmt(a.nearestNeighbor.dG37KcalPerMol, 3)} kcal/mol`,
    `  Tm:                ${fmt(a.nearestNeighbor.tmC)} C`,
    '',
    'Simple methods (delta vs nearest-neighbor):',
    `  Wallace rule:      ${fmt(a.simpleMethods.wallaceC)} C (${fmt(a.deltaVsNearestNeighborC.wallaceC)} C)`,
    `  GC basic:          ${fmt(a.simpleMethods.gcBasicC)} C (${fmt(a.deltaVsNearestNeighborC.gcBasicC)} C)`,
    `  GC salt-adjusted:  ${fmt(a.simpleMethods.gcSaltAdjustedC)} C (${fmt(a.deltaVsNearestNeighborC.gcSaltAdjustedC)} C)`,
  ];
  return lines.join('\n');
}

/**
 * Run the tm subcommand.
 * @param {string[]} positional Positional arguments.
 * @param {object} options Parsed options.
 * @returns {{stdout: string}} Output.
 */
function runTm(positional, options) {
  if (positional.length !== 1) throw new RangeError('tm needs exactly one SEQ argument');
  const analysis = analyzeSequence(positional[0], { conditions: options.conditions });
  return { stdout: options.json ? `${JSON.stringify(analysis, null, 2)}\n` : `${formatTmReport(analysis)}\n` };
}

/**
 * Run the curve subcommand.
 * @param {string[]} positional Positional arguments.
 * @param {object} options Parsed options.
 * @param {{writeFile: Function}} io Injectable IO for tests.
 * @returns {{stdout: string}} Output.
 */
function runCurve(positional, options, io) {
  if (positional.length !== 1) throw new RangeError('curve needs exactly one SEQ argument');
  const seq = normalizeSequence(positional[0]);
  const analysis = analyzeSequence(seq, {
    conditions: options.conditions,
    withCurve: true,
    curve: {
      fromC: options.fromC ?? 20,
      toC: options.toC ?? 100,
      stepC: options.stepC ?? 0.5,
      mode: options.mode ?? 'auto',
      domainSize: options.domainSize ?? 60,
    },
  });
  const csv = toCsv(
    ['temp_c', 'fraction_duplex', 'fraction_melted', 'neg_derivative_per_c'],
    analysis.curve.points.map((p) => [
      round(p.tempC, 3),
      round(p.fractionDuplex, 6),
      round(p.fractionMelted, 6),
      round(p.negDerivative, 6),
    ]),
  );
  const summaryLines = [
    `Sequence:            ${seq}`,
    `Length:              ${analysis.length} nt, GC ${fmt(analysis.gcPercent)}%`,
    `Curve model:         ${analysis.curve.mode}`,
    `Tm (nearest-neigh.): ${fmt(analysis.nearestNeighbor.tmC)} C`,
    `Tm (curve 50%):      ${fmt(analysis.curve.tmFromCurveC)} C`,
    `-dF/dT peak:         ${fmt(analysis.curve.derivativePeakC)} C (peak ${fmt(analysis.curve.derivativePeakValue, 5)} /C)`,
    `Transition width:    ${fmt(analysis.curve.transitionWidthC)} C (10% to 90% melted)`,
  ];
  if (analysis.curve.domains) {
    summaryLines.push('Domains (heuristic, see docs/RESEARCH.md):');
    for (const d of analysis.curve.domains) {
      summaryLines.push(`  ${d.start}-${d.end} (${d.length} bp): Tm ${fmt(d.tmC)} C`);
    }
  }
  if (options.out) {
    io.writeFile(options.out, csv);
    summaryLines.push(`Curve CSV written to ${options.out} (${analysis.curve.points.length} points)`);
    return { stdout: `${summaryLines.join('\n')}\n` };
  }
  return { stdout: `${summaryLines.join('\n')}\n\n${csv}` };
}

/**
 * Run the batch subcommand.
 * @param {string[]} positional Positional arguments.
 * @param {object} options Parsed options.
 * @param {{readFile: Function, writeFile: Function}} io Injectable IO.
 * @returns {{stdout: string}} Output.
 */
function runBatch(positional, options, io) {
  if (positional.length !== 1) throw new RangeError('batch needs exactly one FILE.fasta argument');
  const format = options.json ? 'json' : (options.format ?? 'csv');
  if (!['csv', 'json'].includes(format)) {
    throw new RangeError(`--format must be csv or json, got "${format}"`);
  }
  const records = parseFasta(io.readFile(positional[0]));
  const rows = analyzeBatch(records, options.conditions);
  let output;
  if (format === 'json') {
    output = `${JSON.stringify(rows, null, 2)}\n`;
  } else {
    output = toCsv(
      ['id', 'length', 'gc_percent', 'tm_nn_c', 'tm_wallace_c', 'tm_gc_basic_c', 'tm_gc_salt_adj_c', 'dh_kcal_mol', 'dg37_kcal_mol', 'self_complementary'],
      rows.map((r) => [
        r.id, r.length, r.gcPercent, r.tmNearestNeighborC, r.tmWallaceC,
        r.tmGcBasicC, r.tmGcSaltAdjustedC, r.dHKcalPerMol, r.dG37KcalPerMol, r.selfComplementary,
      ]),
    );
  }
  if (options.out) {
    io.writeFile(options.out, output);
    return { stdout: `Wrote ${rows.length} record(s) to ${options.out}\n` };
  }
  return { stdout: output };
}

/**
 * Run the compare subcommand.
 * @param {string[]} positional Positional arguments (sequences).
 * @param {object} options Parsed options.
 * @returns {{stdout: string}} Output.
 */
function runCompare(positional, options) {
  if (positional.length < 1) throw new RangeError('compare needs at least one SEQ argument');
  const analyses = positional.map((seq) => analyzeSequence(seq, { conditions: options.conditions }));
  if (options.json) return { stdout: `${JSON.stringify(analyses, null, 2)}\n` };
  const header = ['#', 'sequence', 'len', 'GC%', 'Tm_NN', 'Wallace', 'GC_basic', 'GC_salt', 'Wallace-NN'];
  const rows = analyses.map((a, i) => [
    i + 1,
    a.sequence.length > 24 ? `${a.sequence.slice(0, 21)}...` : a.sequence,
    a.length,
    fmt(a.gcPercent, 1),
    fmt(a.nearestNeighbor.tmC),
    fmt(a.simpleMethods.wallaceC),
    fmt(a.simpleMethods.gcBasicC),
    fmt(a.simpleMethods.gcSaltAdjustedC),
    fmt(a.deltaVsNearestNeighborC.wallaceC),
  ]);
  return { stdout: `${toTextTable(header, rows)}\n` };
}

/**
 * Entry point. Returns output instead of printing, so tests can call it.
 * @param {string[]} argv Arguments after `node script`.
 * @param {object} [io] Injectable IO: readFile(path)->string, writeFile(path, text).
 * @returns {{exitCode: number, stdout: string, stderr: string}}
 */
export function main(argv, io = {}) {
  const effectiveIo = {
    readFile: io.readFile ?? ((path) => readFileSync(path, 'utf8')),
    writeFile: io.writeFile ?? ((path, text) => writeFileSync(path, text)),
  };
  try {
    const [command, ...rest] = argv;
    if (command === undefined || command === 'help' || command === '--help' || command === '-h') {
      return { exitCode: 0, stdout: USAGE, stderr: '' };
    }
    const { positional, options } = parseArgs(rest);
    let result;
    if (command === 'tm') result = runTm(positional, options);
    else if (command === 'curve') result = runCurve(positional, options, effectiveIo);
    else if (command === 'batch') result = runBatch(positional, options, effectiveIo);
    else if (command === 'compare') result = runCompare(positional, options);
    else return { exitCode: 2, stdout: '', stderr: `Error: unknown command "${command}"\n\n${USAGE}` };
    return { exitCode: 0, stdout: result.stdout, stderr: '' };
  } catch (error) {
    return { exitCode: 1, stdout: '', stderr: `Error: ${error.message}\n` };
  }
}
