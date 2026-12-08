/**
 * Regenerates every example output in this folder by running the real
 * CLI. Run from the project root:  node examples/run-examples.mjs
 * All sequences are synthetic (see oligos.fasta headers).
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { main } from '../src/cli.js';

const here = dirname(fileURLToPath(import.meta.url));
const io = {
  readFile: (path) => readFileSync(join(here, path), 'utf8'),
  writeFile: (path, text) => writeFileSync(join(here, path), text),
};

/**
 * Run one CLI command, fail loudly on error, and return its stdout.
 * @param {string[]} argv CLI arguments.
 * @returns {string} Captured stdout.
 */
function run(argv) {
  const result = main(argv, io);
  if (result.exitCode !== 0) {
    throw new Error(`Command failed: ${argv.join(' ')}\n${result.stderr}`);
  }
  return result.stdout;
}

// 1. Single-sequence Tm report (synthetic balanced 20-mer).
writeFileSync(join(here, 'output-tm.txt'), run(['tm', 'GCTACGATCGATCGTACGTA']));

// 2. Melting curve: CSV data + summary text.
const curveSummary = run(['curve', 'GCTACGATCGATCGTACGTA', '--out', 'output-curve.csv']);
writeFileSync(join(here, 'output-curve-summary.txt'), curveSummary);

// 3. Batch analysis of the example FASTA.
run(['batch', 'oligos.fasta', '--out', 'output-batch.csv']);

// 4. Method comparison across three synthetic oligos.
writeFileSync(
  join(here, 'output-compare.txt'),
  run(['compare', 'AATTAATTAATTAATTAA', 'GCTACGATCGATCGTACGTA', 'GCGCGCGCGCGCGCGCGCGC']),
);

console.log('Example outputs regenerated: output-tm.txt, output-curve.csv,');
console.log('output-curve-summary.txt, output-batch.csv, output-compare.txt');
