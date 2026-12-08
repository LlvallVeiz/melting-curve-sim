/**
 * Salt corrections for nearest-neighbor Tm calculations.
 *
 * The unified NN parameters are measured in 1 M NaCl. Two published
 * corrections are combined here, following the approach documented for
 * Biopython's Bio.SeqUtils.MeltingTemp module:
 *
 * 1. von Ahsen et al. (2001) sodium-equivalent concentration folds
 *    monovalent cations, Tris, Mg2+, and dNTPs into one [Na_eq]:
 *      [Na_eq] = [Na+] + [K+] + [Tris]/2 + 120 * sqrt([Mg2+] - [dNTPs])
 *    (all concentrations in mM; the Mg2+ term drops out when
 *    [dNTPs] >= [Mg2+]).
 *
 * 2. SantaLucia (1998) entropy salt correction:
 *      dS([Na+]) = dS(1 M) + 0.368 * (N - 1) * ln[Na+]
 *    with [Na+] in mol/L and N the number of base pairs.
 *
 * See docs/RESEARCH.md for references.
 */

/** Default buffer conditions used across the CLI (typical PCR-like). */
export const DEFAULT_CONDITIONS = Object.freeze({
  naMm: 50,
  kMm: 0,
  trisMm: 0,
  mgMm: 0,
  dntpMm: 0,
  ctNm: 250,
});

/**
 * Validate one non-negative finite concentration value.
 * @param {string} name Field name for error messages.
 * @param {number} value Concentration in mM (or nM for ctNm).
 * @returns {number} The validated value.
 */
function requireNonNegative(name, value) {
  if (typeof value !== 'number' || !Number.isFinite(value) || value < 0) {
    throw new RangeError(`${name} must be a finite number >= 0, got ${value}`);
  }
  return value;
}

/**
 * Merge user conditions over the defaults and validate them.
 * @param {object} [conditions] Partial conditions object.
 * @returns {{naMm: number, kMm: number, trisMm: number, mgMm: number,
 *   dntpMm: number, ctNm: number}} Complete validated conditions.
 */
export function resolveConditions(conditions = {}) {
  const merged = { ...DEFAULT_CONDITIONS, ...conditions };
  requireNonNegative('naMm', merged.naMm);
  requireNonNegative('kMm', merged.kMm);
  requireNonNegative('trisMm', merged.trisMm);
  requireNonNegative('mgMm', merged.mgMm);
  requireNonNegative('dntpMm', merged.dntpMm);
  if (typeof merged.ctNm !== 'number' || !Number.isFinite(merged.ctNm) || merged.ctNm <= 0) {
    throw new RangeError(`ctNm (total strand concentration) must be > 0, got ${merged.ctNm}`);
  }
  return merged;
}

/**
 * von Ahsen et al. (2001) sodium-equivalent concentration, in mM.
 * @param {{naMm: number, kMm: number, trisMm: number, mgMm: number, dntpMm: number}} c
 *   Ion concentrations in mM.
 * @returns {number} Sodium-equivalent concentration in mM.
 */
export function sodiumEquivalentMm(c) {
  const monovalent = c.naMm + c.kMm + c.trisMm / 2;
  const freeMg = c.mgMm - c.dntpMm;
  return freeMg > 0 ? monovalent + 120 * Math.sqrt(freeMg) : monovalent;
}

/**
 * SantaLucia (1998) salt correction applied to entropy.
 * @param {number} dS Entropy at 1 M NaCl, cal/(mol*K).
 * @param {number} length Number of base pairs in the duplex.
 * @param {number} naEqMm Sodium-equivalent concentration in mM.
 * @returns {number} Salt-corrected entropy, cal/(mol*K).
 * @throws {RangeError} If the sodium-equivalent concentration is not positive.
 */
export function saltCorrectedEntropy(dS, length, naEqMm) {
  if (!(naEqMm > 0)) {
    throw new RangeError(
      'Sodium-equivalent concentration must be > 0 mM for the salt correction; ' +
        'provide at least one of Na+, K+, Tris, or Mg2+',
    );
  }
  return dS + 0.368 * (length - 1) * Math.log(naEqMm / 1000);
}
