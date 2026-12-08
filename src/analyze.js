/**
 * High-level per-sequence analysis combining composition, NN
 * thermodynamics, simple-method estimates, and curve summary.
 */

import { composition, normalizeSequence } from './sequence.js';
import { resolveConditions } from './salt.js';
import { tmNearestNeighbor } from './thermo.js';
import { simpleEstimates } from './methods.js';
import { meltingCurve, summarizeCurve } from './curve.js';
import { round } from './format.js';

/**
 * Analyze one sequence end to end.
 * @param {string} rawSequence Raw (unnormalized) DNA sequence.
 * @param {object} [options] Analysis options.
 * @param {object} [options.conditions] Buffer conditions (see salt.js).
 * @param {boolean} [options.withCurve=false] Also simulate the melting curve.
 * @param {object} [options.curve] Curve options (see curve.js).
 * @returns {object} Analysis result with composition, NN thermodynamics,
 *   simple estimates, method deltas vs NN, and optional curve summary.
 */
export function analyzeSequence(rawSequence, options = {}) {
  const seq = normalizeSequence(rawSequence);
  const conditions = resolveConditions(options.conditions ?? {});
  const comp = composition(seq);
  const nn = tmNearestNeighbor(seq, conditions);
  const simple = simpleEstimates(seq, conditions);
  const result = {
    sequence: seq,
    length: comp.length,
    gcPercent: round(comp.gcPercent, 2),
    counts: comp.counts,
    selfComplementary: nn.selfComplementary,
    conditions,
    naEqMm: round(nn.naEqMm, 3),
    nearestNeighbor: {
      dHKcalPerMol: round(nn.dH, 3),
      dSCalPerMolK: round(nn.dS, 3),
      dSSaltCalPerMolK: round(nn.dSSalt, 3),
      dG37KcalPerMol: round(nn.dG37, 3),
      tmC: round(nn.tmC, 2),
    },
    simpleMethods: {
      wallaceC: round(simple.wallaceC, 2),
      gcBasicC: round(simple.gcBasicC, 2),
      gcSaltAdjustedC: round(simple.gcSaltAdjustedC, 2),
    },
    deltaVsNearestNeighborC: {
      wallaceC: round(simple.wallaceC - nn.tmC, 2),
      gcBasicC: round(simple.gcBasicC - nn.tmC, 2),
      gcSaltAdjustedC: round(simple.gcSaltAdjustedC - nn.tmC, 2),
    },
  };
  if (options.withCurve) {
    const curve = meltingCurve(seq, { ...(options.curve ?? {}), conditions });
    const summary = summarizeCurve(curve.points);
    result.curve = {
      mode: curve.mode,
      tmFromCurveC: round(summary.tmFromCurveC, 2),
      derivativePeakC: round(summary.derivativePeakC, 2),
      derivativePeakValue: round(summary.derivativePeakValue, 5),
      transitionWidthC: round(summary.transitionWidthC, 2),
      domains: curve.domains,
      points: curve.points,
    };
  }
  return result;
}

/**
 * Analyze FASTA records into flat rows for CSV/JSON batch output.
 * @param {Array<{id: string, sequence: string}>} records Parsed FASTA records.
 * @param {object} [conditions] Buffer conditions (see salt.js).
 * @returns {Array<object>} One flat row per record.
 */
export function analyzeBatch(records, conditions = {}) {
  return records.map((record) => {
    const analysis = analyzeSequence(record.sequence, { conditions });
    return {
      id: record.id,
      length: analysis.length,
      gcPercent: analysis.gcPercent,
      tmNearestNeighborC: analysis.nearestNeighbor.tmC,
      tmWallaceC: analysis.simpleMethods.wallaceC,
      tmGcBasicC: analysis.simpleMethods.gcBasicC,
      tmGcSaltAdjustedC: analysis.simpleMethods.gcSaltAdjustedC,
      dHKcalPerMol: analysis.nearestNeighbor.dHKcalPerMol,
      dG37KcalPerMol: analysis.nearestNeighbor.dG37KcalPerMol,
      selfComplementary: analysis.selfComplementary,
    };
  });
}
