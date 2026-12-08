import assert from 'node:assert/strict';
import { test } from 'node:test';
import {
  domainProfile,
  fractionDuplexTwoState,
  meltingCurve,
  splitDomains,
  summarizeCurve,
} from '../src/curve.js';
import { tmNearestNeighbor } from '../src/thermo.js';

const OLIGO = 'ACGTACGTACGTACGTACGT';

test('two-state curve is monotone and spans 0 to 1 melted', () => {
  const { mode, points } = meltingCurve(OLIGO, { fromC: 20, toC: 100, stepC: 0.5 });
  assert.equal(mode, 'two-state');
  assert.equal(points.length, 161);
  assert.ok(points[0].fractionMelted < 0.01);
  assert.ok(points[points.length - 1].fractionMelted > 0.99);
  for (let i = 1; i < points.length; i += 1) {
    assert.ok(points[i].fractionMelted >= points[i - 1].fractionMelted, `monotone at ${points[i].tempC}`);
    assert.ok(Math.abs(points[i].fractionDuplex + points[i].fractionMelted - 1) < 1e-12);
  }
});

test('curve Tm (50% crossing) matches analytic NN Tm', () => {
  const analytic = tmNearestNeighbor(OLIGO).tmC;
  const { points } = meltingCurve(OLIGO, { fromC: 20, toC: 100, stepC: 0.25 });
  const summary = summarizeCurve(points);
  assert.ok(Math.abs(summary.tmFromCurveC - analytic) < 0.3, `${summary.tmFromCurveC} vs ${analytic}`);
  // The -dF/dT peak (HRM-style readout) sits at the Tm within one step.
  assert.ok(Math.abs(summary.derivativePeakC - analytic) < 1.0);
  assert.ok(summary.derivativePeakValue > 0);
  assert.ok(summary.transitionWidthC > 0);
  assert.ok(summary.t10C < summary.tmFromCurveC && summary.tmFromCurveC < summary.t90C);
});

test('fraction duplex is 0.5 at the analytic Tm (non-self and self-complementary)', () => {
  for (const seq of ['CGTTCCAAAGATGTGGGCATGAGCTTAC', 'GAATTCGAATTC']) {
    const tm = tmNearestNeighbor(seq).tmC;
    const f = fractionDuplexTwoState(seq, tm);
    assert.ok(Math.abs(f - 0.5) < 1e-6, `${seq}: f=${f} at Tm=${tm}`);
  }
});

test('higher salt shifts the whole curve to higher temperatures', () => {
  const low = summarizeCurve(meltingCurve(OLIGO, { conditions: { naMm: 10 } }).points);
  const high = summarizeCurve(meltingCurve(OLIGO, { conditions: { naMm: 500 } }).points);
  assert.ok(high.tmFromCurveC > low.tmFromCurveC);
});

test('domain mode: splitting, merging, and profile sanity', () => {
  const domains = splitDomains('A'.repeat(130), 60);
  assert.equal(domains.length, 3);
  assert.deepEqual(domains.map((d) => [d.start, d.end]), [[1, 60], [61, 120], [121, 130]]);
  // Trailing fragment < 10 merges into the previous domain.
  const merged = splitDomains('A'.repeat(125), 60);
  assert.equal(merged.length, 2);
  assert.equal(merged[1].end, 125);

  const gcRich = domainProfile('GCGCGCGCGC'.repeat(12), {}, 60);
  const atRich = domainProfile('ATATATATAT'.repeat(12), {}, 60);
  assert.ok(gcRich[0].tmC > atRich[0].tmC);
  assert.throws(() => splitDomains('ACGT', 5), RangeError);
});

test('auto mode picks domain model for long sequences and stays monotone', () => {
  const longSeq = 'ACGT'.repeat(40); // 160 nt
  const { mode, points, domains } = meltingCurve(longSeq, {});
  assert.equal(mode, 'domain');
  assert.ok(Array.isArray(domains) && domains.length >= 2);
  for (let i = 1; i < points.length; i += 1) {
    assert.ok(points[i].fractionMelted >= points[i - 1].fractionMelted - 1e-12);
  }
  const forced = meltingCurve(longSeq, { mode: 'two-state' });
  assert.equal(forced.mode, 'two-state');
  assert.equal(forced.domains, null);
});

test('curve input validation', () => {
  assert.throws(() => meltingCurve(OLIGO, { fromC: 100, toC: 20 }), RangeError);
  assert.throws(() => meltingCurve(OLIGO, { stepC: 0 }), RangeError);
  assert.throws(() => meltingCurve(OLIGO, { mode: 'bogus' }), RangeError);
  assert.throws(() => meltingCurve('A', {}), RangeError);
  assert.throws(() => summarizeCurve([{ tempC: 1 }]), RangeError);
});

test('summarizeCurve reports null Tm when the range misses the transition', () => {
  const { points } = meltingCurve(OLIGO, { fromC: 0, toC: 10, stepC: 1 });
  const summary = summarizeCurve(points);
  assert.equal(summary.tmFromCurveC, null);
  assert.equal(summary.transitionWidthC, null);
});
