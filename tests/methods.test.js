import assert from 'node:assert/strict';
import { test } from 'node:test';
import { tmGcBasic, tmGcSaltAdjusted, tmWallace } from '../src/methods.js';
import { tmNearestNeighbor } from '../src/thermo.js';

test('Wallace rule matches the Biopython documented example', () => {
  // Biopython docs: Tm_Wallace('ACGTTGCAATGCCGTA') = 48.0
  assert.equal(tmWallace('ACGTTGCAATGCCGTA'), 48);
  assert.equal(tmWallace('CGTTGA'), 18); // 2*(A+T)=6, 4*(G+C)=12
});

test('GC basic formula arithmetic', () => {
  // 20-mer, 10 GC: 64.9 + 41*(10-16.4)/20 = 51.78
  assert.ok(Math.abs(tmGcBasic('ACGTACGTACGTACGTACGT') - 51.78) < 1e-9);
});

test('salt-adjusted GC formula arithmetic and salt dependence', () => {
  // 81.5 + 0.41*50 - 675/20 + 16.6*log10(0.05) = 56.704...
  const at50 = tmGcSaltAdjusted('ACGTACGTACGTACGTACGT', { naMm: 50 });
  const expected = 81.5 + 0.41 * 50 - 675 / 20 + 16.6 * Math.log10(0.05);
  assert.ok(Math.abs(at50 - expected) < 1e-9);
  assert.ok(tmGcSaltAdjusted('ACGTACGTACGTACGTACGT', { naMm: 500 }) > at50);
  assert.throws(
    () => tmGcSaltAdjusted('ACGT', { naMm: 0, kMm: 0, trisMm: 0, mgMm: 0 }),
    RangeError,
  );
});

test('Wallace rule badly overestimates a 28-mer vs nearest-neighbor', () => {
  const seq = 'CGTTCCAAAGATGTGGGCATGAGCTTAC';
  assert.equal(tmWallace(seq), 84); // also the Biopython documented value
  const nn = tmNearestNeighbor(seq).tmC;
  assert.ok(tmWallace(seq) - nn > 15, `Wallace 84 vs NN ${nn}`);
});
