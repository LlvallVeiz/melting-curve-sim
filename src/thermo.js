/**
 * Nearest-neighbor thermodynamics: dH, dS, dG, and Tm for a DNA duplex.
 *
 * Model (SantaLucia 1998): total dH/dS are the sum of NN stack
 * contributions plus one initiation term per duplex end (terminal G.C
 * vs A.T) and, for self-complementary sequences, a symmetry entropy
 * penalty. Tm follows from dH and the salt-corrected dS:
 *
 *   Tm(K) = dH*1000 / (dS_salt + R * ln(Ct / x))
 *
 * where Ct is the total strand concentration (mol/L) and x = 4 for
 * non-self-complementary duplexes with equal strand concentrations,
 * x = 1 for self-complementary duplexes.
 */

import { INIT_AT, INIT_GC, KELVIN, R_CAL, SYMMETRY_DS, nnParams } from './params.js';
import { isSelfComplementary, requireMinLength } from './sequence.js';
import { resolveConditions, saltCorrectedEntropy, sodiumEquivalentMm } from './salt.js';

/**
 * Sum NN stack contributions plus initiation/symmetry terms at 1 M NaCl.
 * @param {string} seq Normalized sequence (length >= 2).
 * @returns {{dH: number, dS: number, selfComplementary: boolean,
 *   steps: Array<{dinucleotide: string, dH: number, dS: number}>}}
 *   dH in kcal/mol, dS in cal/(mol*K), and the per-step breakdown.
 */
export function sumNearestNeighbor(seq) {
  requireMinLength(seq, 2);
  const steps = [];
  let dH = 0;
  let dS = 0;
  for (let i = 0; i < seq.length - 1; i += 1) {
    const dinucleotide = seq.slice(i, i + 2);
    const params = nnParams(dinucleotide);
    steps.push({ dinucleotide, dH: params.dH, dS: params.dS });
    dH += params.dH;
    dS += params.dS;
  }
  for (const terminal of [seq[0], seq[seq.length - 1]]) {
    const init = terminal === 'G' || terminal === 'C' ? INIT_GC : INIT_AT;
    dH += init.dH;
    dS += init.dS;
  }
  const selfComplementary = isSelfComplementary(seq);
  if (selfComplementary) dS += SYMMETRY_DS;
  return { dH, dS, selfComplementary, steps };
}

/**
 * Gibbs free energy of duplex formation at a given temperature.
 * @param {number} dH Enthalpy, kcal/mol.
 * @param {number} dS Entropy, cal/(mol*K).
 * @param {number} [tempC=37] Temperature in Celsius.
 * @returns {number} dG in kcal/mol.
 */
export function deltaG(dH, dS, tempC = 37) {
  return dH - ((tempC + KELVIN) * dS) / 1000;
}

/**
 * Full nearest-neighbor Tm analysis under given buffer conditions.
 * @param {string} seq Normalized sequence.
 * @param {object} [conditions] See resolveConditions in salt.js.
 * @returns {{dH: number, dS: number, dSSalt: number, dG37: number,
 *   tmC: number, tmK: number, naEqMm: number, ctM: number,
 *   selfComplementary: boolean, steps: Array<object>}}
 *   Thermodynamics and melting temperature (Celsius and Kelvin).
 */
export function tmNearestNeighbor(seq, conditions = {}) {
  const c = resolveConditions(conditions);
  const { dH, dS, selfComplementary, steps } = sumNearestNeighbor(seq);
  const naEqMm = sodiumEquivalentMm(c);
  const dSSalt = saltCorrectedEntropy(dS, seq.length, naEqMm);
  const ctM = c.ctNm * 1e-9;
  const divisor = selfComplementary ? 1 : 4;
  const denominator = dSSalt + R_CAL * Math.log(ctM / divisor);
  if (denominator === 0) {
    throw new RangeError('Tm denominator is zero for these conditions');
  }
  const tmK = (dH * 1000) / denominator;
  return {
    dH,
    dS,
    dSSalt,
    dG37: deltaG(dH, dSSalt, 37),
    tmC: tmK - KELVIN,
    tmK,
    naEqMm,
    ctM,
    selfComplementary,
    steps,
  };
}
