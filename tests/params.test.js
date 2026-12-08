import assert from 'node:assert/strict';
import { test } from 'node:test';
import { INIT_AT, INIT_GC, NN_CANONICAL, SYMMETRY_DS, nnParams } from '../src/params.js';
import { reverseComplement } from '../src/sequence.js';

// Expected values transcribed from SantaLucia (1998) PNAS 95:1460-1465,
// Table 2 (unified oligonucleotide parameters in 1 M NaCl).
const EXPECTED = {
  'AA/TT': [-7.9, -22.2],
  'AT/TA': [-7.2, -20.4],
  'TA/AT': [-7.2, -21.3],
  'CA/GT': [-8.5, -22.7],
  'GT/CA': [-8.4, -22.4],
  'CT/GA': [-7.8, -21.0],
  'GA/CT': [-8.2, -22.2],
  'CG/GC': [-10.6, -27.2],
  'GC/CG': [-9.8, -24.4],
  'GG/CC': [-8.0, -19.9],
};

test('canonical NN parameters match SantaLucia 1998 Table 2', () => {
  assert.deepEqual(Object.keys(NN_CANONICAL).sort(), Object.keys(EXPECTED).sort());
  for (const [label, [dH, dS]] of Object.entries(EXPECTED)) {
    assert.equal(NN_CANONICAL[label].dH, dH, `${label} dH`);
    assert.equal(NN_CANONICAL[label].dS, dS, `${label} dS`);
  }
});

test('initiation and symmetry terms match the published values', () => {
  assert.deepEqual({ ...INIT_GC }, { dH: 0.1, dS: -2.8 });
  assert.deepEqual({ ...INIT_AT }, { dH: 2.3, dS: 4.1 });
  assert.equal(SYMMETRY_DS, -1.4);
});

test('dinucleotide lookup is symmetric under reverse complement', () => {
  for (const di of ['AA', 'AT', 'TA', 'CA', 'GT', 'CT', 'GA', 'CG', 'GC', 'GG', 'AC', 'TG', 'AG', 'TC', 'CC', 'TT']) {
    assert.deepEqual(nnParams(di), nnParams(reverseComplement(di)), di);
  }
});

test('dG37 derived from dH/dS matches published unified dG37 (within rounding)', () => {
  // Published unified dG37 (kcal/mol), SantaLucia 1998 Table 1, last column.
  const published = {
    'AA/TT': -1.0, 'AT/TA': -0.88, 'TA/AT': -0.58, 'CA/GT': -1.45, 'GT/CA': -1.44,
    'CT/GA': -1.28, 'GA/CT': -1.3, 'CG/GC': -2.17, 'GC/CG': -2.24, 'GG/CC': -1.84,
  };
  for (const [label, dG37] of Object.entries(published)) {
    const { dH, dS } = NN_CANONICAL[label];
    const computed = dH - (310.15 * dS) / 1000;
    assert.ok(Math.abs(computed - dG37) < 0.02, `${label}: computed ${computed} vs published ${dG37}`);
  }
});

test('nnParams rejects unknown dinucleotides', () => {
  assert.throws(() => nnParams('AX'), RangeError);
  assert.throws(() => nnParams('A'), RangeError);
});
