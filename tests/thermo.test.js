import assert from 'node:assert/strict';
import { test } from 'node:test';
import { saltCorrectedEntropy, sodiumEquivalentMm } from '../src/salt.js';
import { deltaG, sumNearestNeighbor, tmNearestNeighbor } from '../src/thermo.js';

test('hand calculation: CGTTGA (SantaLucia 1998 Fig. 1 example duplex)', () => {
  // Steps: CG (-10.6/-27.2), GT (-8.4/-22.4), TT (-7.9/-22.2),
  // TG (-8.5/-22.7), GA (-8.2/-22.2). Initiation: 5' C -> G.C term
  // (0.1/-2.8), 3' A -> A.T term (2.3/4.1). Not self-complementary.
  const { dH, dS, selfComplementary } = sumNearestNeighbor('CGTTGA');
  assert.equal(selfComplementary, false);
  assert.ok(Math.abs(dH - -41.2) < 1e-9, `dH ${dH}`);
  assert.ok(Math.abs(dS - -115.4) < 1e-9, `dS ${dS}`);
  // dG37 = -41.2 - 310.15 * (-115.4)/1000 = -5.409 kcal/mol
  assert.ok(Math.abs(deltaG(dH, dS, 37) - -5.409) < 0.001);
});

test('hand calculation: Tm of CGTTGA at 1 M NaCl, Ct = 1 mM', () => {
  // Tm(K) = -41200 / (-115.4 + 1.987 * ln(1e-3 / 4))
  const expectedK = -41200 / (-115.4 + 1.987 * Math.log(1e-3 / 4));
  const result = tmNearestNeighbor('CGTTGA', { naMm: 1000, ctNm: 1e6 });
  assert.ok(Math.abs(result.tmK - expectedK) < 0.01, `${result.tmK} vs ${expectedK}`);
  assert.ok(Math.abs(result.tmC - (expectedK - 273.15)) < 0.01);
});

test('symmetry correction applies only to self-complementary sequences', () => {
  // ACGTACGT steps: AC,CG,GT,TA,AC,CG,GT -> dS steps sum, plus two
  // A.T initiation terms (both ends are A/T), minus 1.4 symmetry.
  const { dS, selfComplementary } = sumNearestNeighbor('ACGTACGT');
  assert.equal(selfComplementary, true);
  const stepsDs = -22.4 - 27.2 - 22.4 - 21.3 - 22.4 - 27.2 - 22.4;
  assert.ok(Math.abs(dS - (stepsDs + 4.1 + 4.1 - 1.4)) < 1e-9);
});

test('von Ahsen sodium-equivalent concentration', () => {
  const base = { naMm: 50, kMm: 0, trisMm: 0, mgMm: 0, dntpMm: 0 };
  assert.equal(sodiumEquivalentMm(base), 50);
  // 50 + 120*sqrt(1.5) = 196.969...
  assert.ok(Math.abs(sodiumEquivalentMm({ ...base, mgMm: 1.5 }) - 196.969) < 0.01);
  // dNTPs >= Mg2+ removes the Mg2+ term entirely.
  assert.equal(sodiumEquivalentMm({ ...base, mgMm: 1.5, dntpMm: 2 }), 50);
  // K+ counts 1:1, Tris counts 1/2.
  assert.equal(sodiumEquivalentMm({ naMm: 10, kMm: 20, trisMm: 20, mgMm: 0, dntpMm: 0 }), 40);
});

test('salt correction is identity at 1 M and lowers entropy below it', () => {
  assert.equal(saltCorrectedEntropy(-100, 20, 1000), -100);
  assert.ok(saltCorrectedEntropy(-100, 20, 50) < -100);
  assert.throws(() => saltCorrectedEntropy(-100, 20, 0), RangeError);
});

test('Tm increases with salt and with strand concentration', () => {
  const seq = 'ACGTACGTACGTACGTACGT';
  const lowSalt = tmNearestNeighbor(seq, { naMm: 10 }).tmC;
  const highSalt = tmNearestNeighbor(seq, { naMm: 500 }).tmC;
  assert.ok(highSalt > lowSalt, `${highSalt} > ${lowSalt}`);
  const lowCt = tmNearestNeighbor(seq, { ctNm: 25 }).tmC;
  const highCt = tmNearestNeighbor(seq, { ctNm: 2500 }).tmC;
  assert.ok(highCt > lowCt, `${highCt} > ${lowCt}`);
  const withMg = tmNearestNeighbor(seq, { naMm: 50, mgMm: 1.5, dntpMm: 0.2 }).tmC;
  const withoutMg = tmNearestNeighbor(seq, { naMm: 50 }).tmC;
  assert.ok(withMg > withoutMg);
});

test('cross-check against Biopython documented Tm_NN example', () => {
  // Biopython 1.81 docs: Tm_NN('CGTTCCAAAGATGTGGGCATGAGCTTAC') = 60.32 C
  // at 50 mM Na+ with 50 nM of each strand (Ct = 100 nM total), using the
  // Allawi & SantaLucia (1997) table. Our SantaLucia (1998) unified table
  // is a close relative, so agreement within 1.5 C is expected, not exact.
  const ours = tmNearestNeighbor('CGTTCCAAAGATGTGGGCATGAGCTTAC', { naMm: 50, ctNm: 100 }).tmC;
  assert.ok(Math.abs(ours - 60.32) < 1.5, `ours ${ours} vs Biopython 60.32`);
});

test('invalid thermodynamics inputs throw', () => {
  assert.throws(() => sumNearestNeighbor('A'), RangeError);
  assert.throws(() => tmNearestNeighbor('ACGT', { ctNm: 0 }), RangeError);
  assert.throws(() => tmNearestNeighbor('ACGT', { naMm: -5 }), RangeError);
  assert.throws(() => tmNearestNeighbor('ACGT', { naMm: 0, kMm: 0, trisMm: 0, mgMm: 0 }), RangeError);
});
