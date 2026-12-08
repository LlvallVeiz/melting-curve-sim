/**
 * Melting-curve simulation.
 *
 * Two models are provided:
 *
 * 1. Two-state (default for oligos): the duplex is either fully formed
 *    or fully dissociated. The fraction of duplex at temperature T is
 *    solved exactly from the bimolecular equilibrium A + B <-> AB
 *    (equal strand concentrations) using the NN dH/dS, so the curve's
 *    50% point coincides with the analytic NN Tm by construction.
 *    This mirrors the two-state assumption behind the Tm equation in
 *    SantaLucia (1998) and the IDT OligoAnalyzer model.
 *
 * 2. Domain approximation (for longer sequences): the sequence is split
 *    into contiguous domains; each domain melts as an independent
 *    two-state unit with a concentration-independent Tm = dH/dS
 *    (the polymer limit noted by SantaLucia 1998), and the overall
 *    curve is the length-weighted average. This is a heuristic, NOT a
 *    statistical-mechanical partition-function (Poland-Scheraga)
 *    calculation: real long DNA melts through partially melted
 *    intermediates, which this model cannot represent. It is useful
 *    for seeing multi-domain shoulders, not for quantitative HRM
 *    prediction. See docs/RESEARCH.md.
 *
 * The derivative trace -dF/dT (F = fraction duplex, a fluorescence
 * proxy) is reported alongside, matching how qPCR/HRM melt peaks are
 * read: the peak of -dF/dT marks the Tm.
 */

import { KELVIN, R_CAL, nnParams } from './params.js';
import { requireMinLength } from './sequence.js';
import { resolveConditions, saltCorrectedEntropy, sodiumEquivalentMm } from './salt.js';
import { sumNearestNeighbor } from './thermo.js';

/** Sequences longer than this use the domain model in "auto" mode. */
export const DOMAIN_MODE_MIN_LENGTH = 81;

/**
 * Fraction duplex from the equilibrium ratio q = f / (1 - f)^2,
 * solved in a numerically stable form.
 * @param {number} lnQ Natural log of q.
 * @returns {number} Fraction duplex in [0, 1].
 */
function fractionFromLnQ(lnQ) {
  if (lnQ > 40) return 1 - Math.exp(-lnQ / 2);
  if (lnQ < -40) return Math.exp(lnQ);
  const q = Math.exp(lnQ);
  return (2 * q) / (2 * q + 1 + Math.sqrt(4 * q + 1));
}

/**
 * Precompute the thermodynamic quantities a two-state curve needs.
 * @param {string} seq Normalized sequence.
 * @param {object} conditions Resolved buffer conditions.
 * @returns {{dHCal: number, dSSalt: number, selfComplementary: boolean, ctM: number}}
 */
function twoStateTerms(seq, conditions) {
  const { dH, dS, selfComplementary } = sumNearestNeighbor(seq);
  const naEqMm = sodiumEquivalentMm(conditions);
  return {
    dHCal: dH * 1000,
    dSSalt: saltCorrectedEntropy(dS, seq.length, naEqMm),
    selfComplementary,
    ctM: conditions.ctNm * 1e-9,
  };
}

/**
 * Fraction of duplex at one temperature under the two-state model.
 * @param {string} seq Normalized sequence.
 * @param {number} tempC Temperature in Celsius.
 * @param {object} [conditions] Buffer conditions (see salt.js).
 * @returns {number} Fraction duplex in [0, 1].
 */
export function fractionDuplexTwoState(seq, tempC, conditions = {}) {
  const c = resolveConditions(conditions);
  const terms = twoStateTerms(seq, c);
  return fractionDuplexFromTerms(terms, tempC);
}

/**
 * Fraction duplex from precomputed two-state terms.
 * @param {{dHCal: number, dSSalt: number, selfComplementary: boolean, ctM: number}} terms
 * @param {number} tempC Temperature in Celsius.
 * @returns {number} Fraction duplex in [0, 1].
 */
function fractionDuplexFromTerms(terms, tempC) {
  const tempK = tempC + KELVIN;
  if (!(tempK > 0)) throw new RangeError(`Temperature must be above absolute zero, got ${tempC} C`);
  const dGCal = terms.dHCal - tempK * terms.dSSalt;
  const lnK = -dGCal / (R_CAL * tempK);
  // Non-self-complementary, equal strands: q = K * Ct/2.
  // Self-complementary: q = 2 * K * Ct. Both give f = 0.5 at the analytic Tm.
  const lnQ = terms.selfComplementary ? lnK + Math.log(2 * terms.ctM) : lnK + Math.log(terms.ctM / 2);
  return fractionFromLnQ(lnQ);
}

/**
 * Split a sequence into contiguous domains for the domain model.
 * A trailing fragment shorter than 10 bases is merged into the
 * previous domain so every domain has a meaningful NN sum.
 * @param {string} seq Normalized sequence.
 * @param {number} domainSize Target domain length in bases.
 * @returns {Array<{start: number, end: number, sequence: string}>}
 *   1-based inclusive coordinates.
 */
export function splitDomains(seq, domainSize = 60) {
  requireMinLength(seq, 2);
  if (!Number.isInteger(domainSize) || domainSize < 10) {
    throw new RangeError(`domainSize must be an integer >= 10, got ${domainSize}`);
  }
  const domains = [];
  for (let start = 0; start < seq.length; start += domainSize) {
    domains.push({ start: start + 1, end: Math.min(start + domainSize, seq.length), sequence: seq.slice(start, start + domainSize) });
  }
  if (domains.length > 1 && domains[domains.length - 1].sequence.length < 10) {
    const last = domains.pop();
    const prev = domains[domains.length - 1];
    prev.end = last.end;
    prev.sequence += last.sequence;
  }
  return domains;
}

/**
 * Per-domain thermodynamics (steps only, polymer-style Tm = dH/dS).
 * @param {string} seq Normalized sequence.
 * @param {object} [conditions] Buffer conditions (see salt.js).
 * @param {number} [domainSize=60] Target domain length.
 * @returns {Array<{start: number, end: number, length: number, tmC: number,
 *   dH: number, dSSalt: number}>} Domain profile.
 */
export function domainProfile(seq, conditions = {}, domainSize = 60) {
  const c = resolveConditions(conditions);
  const naEqMm = sodiumEquivalentMm(c);
  return splitDomains(seq, domainSize).map((domain) => {
    let dH = 0;
    let dS = 0;
    for (let i = 0; i < domain.sequence.length - 1; i += 1) {
      const params = nnParams(domain.sequence.slice(i, i + 2));
      dH += params.dH;
      dS += params.dS;
    }
    const dSSalt = saltCorrectedEntropy(dS, domain.sequence.length, naEqMm);
    return {
      start: domain.start,
      end: domain.end,
      length: domain.sequence.length,
      tmC: (dH * 1000) / dSSalt - KELVIN,
      dH,
      dSSalt,
    };
  });
}

/**
 * Fraction melted at one temperature under the domain model.
 * @param {Array<{length: number, dH: number, dSSalt: number}>} profile
 * @param {number} tempC Temperature in Celsius.
 * @returns {number} Length-weighted fraction melted in [0, 1].
 */
function domainFractionMelted(profile, tempC) {
  const tempK = tempC + KELVIN;
  let weighted = 0;
  let totalLength = 0;
  for (const domain of profile) {
    const dGCal = domain.dH * 1000 - tempK * domain.dSSalt;
    const melted = 1 / (1 + Math.exp(-dGCal / (R_CAL * tempK)));
    weighted += melted * domain.length;
    totalLength += domain.length;
  }
  return weighted / totalLength;
}

/**
 * Validate curve range options.
 * @param {{fromC: number, toC: number, stepC: number}} range
 */
function requireValidRange({ fromC, toC, stepC }) {
  for (const [name, value] of Object.entries({ fromC, toC, stepC })) {
    if (typeof value !== 'number' || !Number.isFinite(value)) {
      throw new RangeError(`${name} must be a finite number, got ${value}`);
    }
  }
  if (!(toC > fromC)) throw new RangeError(`toC (${toC}) must be greater than fromC (${fromC})`);
  if (!(stepC > 0)) throw new RangeError(`stepC must be > 0, got ${stepC}`);
  if ((toC - fromC) / stepC > 100000) throw new RangeError('Curve range/step would produce too many points');
}

/**
 * Simulate a melting curve.
 * @param {string} seq Normalized sequence.
 * @param {object} [options] Curve options.
 * @param {number} [options.fromC=20] Start temperature, Celsius.
 * @param {number} [options.toC=100] End temperature, Celsius.
 * @param {number} [options.stepC=0.5] Temperature step, Celsius.
 * @param {'auto'|'two-state'|'domain'} [options.mode='auto'] Model selection.
 * @param {number} [options.domainSize=60] Domain length for domain mode.
 * @param {object} [options.conditions] Buffer conditions (see salt.js).
 * @returns {{mode: string, points: Array<{tempC: number, fractionDuplex: number,
 *   fractionMelted: number, negDerivative: number}>,
 *   domains: Array<object>|null}} Curve points with -dF/dT per point.
 */
export function meltingCurve(seq, options = {}) {
  requireMinLength(seq, 2);
  const {
    fromC = 20,
    toC = 100,
    stepC = 0.5,
    mode = 'auto',
    domainSize = 60,
    conditions = {},
  } = options;
  requireValidRange({ fromC, toC, stepC });
  if (!['auto', 'two-state', 'domain'].includes(mode)) {
    throw new RangeError(`mode must be "auto", "two-state", or "domain", got "${mode}"`);
  }
  const resolvedMode = mode === 'auto' ? (seq.length >= DOMAIN_MODE_MIN_LENGTH ? 'domain' : 'two-state') : mode;
  const c = resolveConditions(conditions);

  let fractionMeltedAt;
  let domains = null;
  if (resolvedMode === 'two-state') {
    const terms = twoStateTerms(seq, c);
    fractionMeltedAt = (tempC) => 1 - fractionDuplexFromTerms(terms, tempC);
  } else {
    domains = domainProfile(seq, c, domainSize);
    fractionMeltedAt = (tempC) => domainFractionMelted(domains, tempC);
  }

  const points = [];
  const count = Math.round((toC - fromC) / stepC);
  for (let i = 0; i <= count; i += 1) {
    const tempC = fromC + i * stepC;
    const fractionMelted = fractionMeltedAt(tempC);
    points.push({ tempC, fractionDuplex: 1 - fractionMelted, fractionMelted, negDerivative: 0 });
  }
  for (let i = 0; i < points.length; i += 1) {
    const prev = points[Math.max(0, i - 1)];
    const next = points[Math.min(points.length - 1, i + 1)];
    const span = next.tempC - prev.tempC;
    points[i].negDerivative = span > 0 ? -(next.fractionDuplex - prev.fractionDuplex) / span : 0;
  }
  return { mode: resolvedMode, points, domains };
}

/**
 * Interpolate the temperature where fraction melted crosses a level.
 * @param {Array<{tempC: number, fractionMelted: number}>} points
 * @param {number} level Melted fraction level in (0, 1).
 * @returns {number|null} Temperature in Celsius, or null if not crossed.
 */
function crossingTemperature(points, level) {
  for (let i = 1; i < points.length; i += 1) {
    const a = points[i - 1];
    const b = points[i];
    if (a.fractionMelted <= level && b.fractionMelted >= level && b.fractionMelted > a.fractionMelted) {
      const t = (level - a.fractionMelted) / (b.fractionMelted - a.fractionMelted);
      return a.tempC + t * (b.tempC - a.tempC);
    }
  }
  return null;
}

/**
 * Summarize a simulated curve: Tm from the 50% crossing, the -dF/dT
 * peak, and the 10%-90% transition width.
 * @param {Array<{tempC: number, fractionMelted: number, negDerivative: number}>} points
 * @returns {{tmFromCurveC: number|null, derivativePeakC: number,
 *   derivativePeakValue: number, t10C: number|null, t90C: number|null,
 *   transitionWidthC: number|null}}
 */
export function summarizeCurve(points) {
  if (!Array.isArray(points) || points.length < 2) {
    throw new RangeError('summarizeCurve needs at least 2 curve points');
  }
  let peak = points[0];
  for (const point of points) {
    if (point.negDerivative > peak.negDerivative) peak = point;
  }
  const t10C = crossingTemperature(points, 0.1);
  const t90C = crossingTemperature(points, 0.9);
  return {
    tmFromCurveC: crossingTemperature(points, 0.5),
    derivativePeakC: peak.tempC,
    derivativePeakValue: peak.negDerivative,
    t10C,
    t90C,
    transitionWidthC: t10C !== null && t90C !== null ? t90C - t10C : null,
  };
}
