import assert from 'node:assert/strict';
import { test } from 'node:test';
import {
  composition,
  dinucleotideCounts,
  isSelfComplementary,
  normalizeSequence,
  reverseComplement,
} from '../src/sequence.js';

test('normalizeSequence uppercases and strips whitespace', () => {
  assert.equal(normalizeSequence(' acgt\nACGT '), 'ACGTACGT');
});

test('normalizeSequence rejects empty and invalid input', () => {
  assert.throws(() => normalizeSequence(''), RangeError);
  assert.throws(() => normalizeSequence('   '), RangeError);
  assert.throws(() => normalizeSequence('ACGN'), /Invalid base "N" at position 4/);
  assert.throws(() => normalizeSequence('ACGU'), RangeError);
  assert.throws(() => normalizeSequence(42), TypeError);
});

test('reverseComplement and self-complementarity', () => {
  assert.equal(reverseComplement('CGTTGA'), 'TCAACG');
  assert.equal(isSelfComplementary('ACGTACGT'), true);
  assert.equal(isSelfComplementary('CGTTGA'), false);
  assert.equal(isSelfComplementary('GAATTC'), true);
});

test('composition counts bases and GC percent', () => {
  const comp = composition('CGTTCCAAAGATGTGGGCATGAGCTTAC');
  assert.equal(comp.length, 28);
  assert.deepEqual(comp.counts, { A: 7, C: 6, G: 8, T: 7 });
  assert.equal(comp.gcPercent, 50);
  assert.equal(comp.atPercent, 50);
  assert.ok(Math.abs(comp.fractions.A - 0.25) < 1e-12);
});

test('dinucleotideCounts tallies every step', () => {
  const counts = dinucleotideCounts('CGTTGA');
  assert.deepEqual(
    Object.fromEntries(counts),
    { CG: 1, GT: 1, TT: 1, TG: 1, GA: 1 },
  );
  assert.equal(dinucleotideCounts('AAAA').get('AA'), 3);
});
