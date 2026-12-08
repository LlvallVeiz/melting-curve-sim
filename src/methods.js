/**
 * Simple empirical Tm estimators used as comparison baselines.
 *
 * - Wallace rule: Tm = 2*(A+T) + 4*(G+C). A rule of thumb for short
 *   oligos; it ignores sequence order, salt, and concentration.
 * - Basic GC formula: Tm = 64.9 + 41*(#GC - 16.4)/N.
 * - Salt-adjusted GC formula (Marmur & Doty / Schildkraut & Lifson
 *   lineage, as tabulated in the Biopython MeltingTemp documentation):
 *   Tm = 81.5 + 0.41*(%GC) - 675/N + 16.6*log10[Na_eq in mol/L].
 *
 * These are intentionally crude; the project reports them next to the
 * nearest-neighbor result so users can see how far rules of thumb drift.
 * See docs/RESEARCH.md.
 */

import { composition } from './sequence.js';
import { resolveConditions, sodiumEquivalentMm } from './salt.js';

/**
 * Wallace rule Tm estimate.
 * @param {string} seq Normalized sequence.
 * @returns {number} Tm in Celsius.
 */
export function tmWallace(seq) {
  const { counts } = composition(seq);
  return 2 * (counts.A + counts.T) + 4 * (counts.G + counts.C);
}

/**
 * Basic GC-content Tm estimate (no salt term).
 * @param {string} seq Normalized sequence.
 * @returns {number} Tm in Celsius.
 */
export function tmGcBasic(seq) {
  const { counts, length } = composition(seq);
  return 64.9 + (41 * (counts.G + counts.C - 16.4)) / length;
}

/**
 * Salt-adjusted GC-content Tm estimate using the von Ahsen
 * sodium-equivalent concentration.
 * @param {string} seq Normalized sequence.
 * @param {object} [conditions] Buffer conditions (see salt.js).
 * @returns {number} Tm in Celsius.
 * @throws {RangeError} If the sodium-equivalent concentration is not positive.
 */
export function tmGcSaltAdjusted(seq, conditions = {}) {
  const c = resolveConditions(conditions);
  const naEqMm = sodiumEquivalentMm(c);
  if (!(naEqMm > 0)) {
    throw new RangeError('Sodium-equivalent concentration must be > 0 mM');
  }
  const { gcPercent, length } = composition(seq);
  return 81.5 + 0.41 * gcPercent - 675 / length + 16.6 * Math.log10(naEqMm / 1000);
}

/**
 * All simple-method estimates for one sequence.
 * @param {string} seq Normalized sequence.
 * @param {object} [conditions] Buffer conditions (see salt.js).
 * @returns {{wallaceC: number, gcBasicC: number, gcSaltAdjustedC: number}}
 */
export function simpleEstimates(seq, conditions = {}) {
  return {
    wallaceC: tmWallace(seq),
    gcBasicC: tmGcBasic(seq),
    gcSaltAdjustedC: tmGcSaltAdjusted(seq, conditions),
  };
}
