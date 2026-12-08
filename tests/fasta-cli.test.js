import assert from 'node:assert/strict';
import { test } from 'node:test';
import { main, parseArgs } from '../src/cli.js';
import { parseFasta } from '../src/fasta.js';

const FASTA = `>oligo_a synthetic test oligo
ACGTACGTAC
GTACGTACGT
>oligo_b
CGTTCCAAAGATGTGGGCATGAGCTTAC
`;

test('parseFasta reads multi-line multi-record input', () => {
  const records = parseFasta(FASTA);
  assert.equal(records.length, 2);
  assert.equal(records[0].id, 'oligo_a');
  assert.equal(records[0].description, 'synthetic test oligo');
  assert.equal(records[0].sequence, 'ACGTACGTACGTACGTACGT');
  assert.equal(records[1].sequence.length, 28);
});

test('parseFasta rejects malformed input with record context', () => {
  assert.throws(() => parseFasta('ACGT\n'), /before first header/);
  assert.throws(() => parseFasta('>empty\n'), /has no sequence/);
  assert.throws(() => parseFasta('>bad\nACGN\n'), /record "bad".*Invalid base/);
  assert.throws(() => parseFasta(''), /no records/);
  assert.throws(() => parseFasta('>\nACGT\n'), /header .* is empty/);
});

test('parseArgs separates positionals, flags, and buffer options', () => {
  const { positional, options } = parseArgs(['ACGT', '--na-mM', '100', '--mg-mM', '1.5', '--json']);
  assert.deepEqual(positional, ['ACGT']);
  assert.equal(options.conditions.naMm, 100);
  assert.equal(options.conditions.mgMm, 1.5);
  assert.equal(options.json, true);
  assert.throws(() => parseArgs(['--nope']), /Unknown option/);
  assert.throws(() => parseArgs(['--na-mM', 'abc']), /numeric/);
  assert.throws(() => parseArgs(['--out']), /needs a value/);
});

test('CLI tm prints NN report and JSON', () => {
  const text = main(['tm', 'CGTTGA']);
  assert.equal(text.exitCode, 0);
  assert.match(text.stdout, /Tm:\s+-5\.40 C/);
  assert.match(text.stdout, /Wallace rule:\s+18\.00 C/);

  const json = main(['tm', 'CGTTGA', '--json']);
  const parsed = JSON.parse(json.stdout);
  assert.equal(parsed.nearestNeighbor.dHKcalPerMol, -41.2);
  assert.equal(parsed.length, 6);
});

test('CLI curve writes CSV via injected IO and summarizes', () => {
  const written = {};
  const io = { writeFile: (path, text) => { written[path] = text; } };
  const result = main(['curve', 'ACGTACGTACGTACGTACGT', '--out', 'curve.csv'], io);
  assert.equal(result.exitCode, 0);
  assert.match(result.stdout, /Tm \(curve 50%\):\s+56\.13 C/);
  assert.match(result.stdout, /-dF\/dT peak:/);
  const lines = written['curve.csv'].trim().split('\n');
  assert.equal(lines[0], 'temp_c,fraction_duplex,fraction_melted,neg_derivative_per_c');
  assert.equal(lines.length, 162); // header + 161 points
});

test('CLI batch produces CSV and JSON from FASTA via injected IO', () => {
  const io = { readFile: () => FASTA };
  const csv = main(['batch', 'input.fasta'], io);
  assert.equal(csv.exitCode, 0);
  const lines = csv.stdout.trim().split('\n');
  assert.equal(lines.length, 3);
  assert.match(lines[1], /^oligo_a,20,50,56\.13,60,/);
  assert.match(lines[2], /^oligo_b,28,50,61\.92,84,/);

  const json = main(['batch', 'input.fasta', '--format', 'json'], io);
  const rows = JSON.parse(json.stdout);
  assert.equal(rows.length, 2);
  assert.equal(rows[0].tmNearestNeighborC, 56.13);

  const badFormat = main(['batch', 'input.fasta', '--format', 'yaml'], io);
  assert.equal(badFormat.exitCode, 1);
});

test('CLI compare renders a method table', () => {
  const result = main(['compare', 'ACGTACGTACGTACGTACGT', 'CGTTCCAAAGATGTGGGCATGAGCTTAC']);
  assert.equal(result.exitCode, 0);
  assert.match(result.stdout, /Tm_NN/);
  assert.match(result.stdout, /56\.13/);
  assert.match(result.stdout, /61\.92/);
});

test('CLI error handling: bad sequence, unknown command, missing args', () => {
  const badSeq = main(['tm', 'ACGN']);
  assert.equal(badSeq.exitCode, 1);
  assert.match(badSeq.stderr, /Invalid base/);

  const unknown = main(['frobnicate']);
  assert.equal(unknown.exitCode, 2);
  assert.match(unknown.stderr, /unknown command/);

  assert.equal(main(['tm']).exitCode, 1);
  assert.equal(main(['compare']).exitCode, 1);
  assert.equal(main(['help']).exitCode, 0);
  assert.match(main([]).stdout, /Usage:/);
});
