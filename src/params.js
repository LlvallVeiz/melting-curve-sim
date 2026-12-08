/**
 * Unified nearest-neighbor (NN) parameters for DNA/DNA duplexes.
 *
 * Source: SantaLucia, J. Jr. (1998) "A unified view of polymer, dumbbell,
 * and oligonucleotide DNA nearest-neighbor thermodynamics",
 * Proc. Natl. Acad. Sci. USA 95(4):1460-1465, Table 2.
 * Values are for 1 M NaCl: dH in kcal/mol, dS in cal/(mol*K).
 * See docs/RESEARCH.md for the full reference and URL.
 */

/** Gas constant in cal/(mol*K), as used by SantaLucia (1998). */
export const R_CAL = 1.987;

/** Kelvin offset for Celsius conversion. */
export const KELVIN = 273.15;

/**
 * The 10 unique Watson-Crick NN stacks, keyed by the canonical
 * "5'-XY-3' / 3'-WZ-5'" label used in the literature.
 */
export const NN_CANONICAL = Object.freeze({
  'AA/TT': Object.freeze({ dH: -7.9, dS: -22.2 }),
  'AT/TA': Object.freeze({ dH: -7.2, dS: -20.4 }),
  'TA/AT': Object.freeze({ dH: -7.2, dS: -21.3 }),
  'CA/GT': Object.freeze({ dH: -8.5, dS: -22.7 }),
  'GT/CA': Object.freeze({ dH: -8.4, dS: -22.4 }),
  'CT/GA': Object.freeze({ dH: -7.8, dS: -21.0 }),
  'GA/CT': Object.freeze({ dH: -8.2, dS: -22.2 }),
  'CG/GC': Object.freeze({ dH: -10.6, dS: -27.2 }),
  'GC/CG': Object.freeze({ dH: -9.8, dS: -24.4 }),
  'GG/CC': Object.freeze({ dH: -8.0, dS: -19.9 }),
});

/**
 * Lookup by top-strand 5'->3' dinucleotide (16 entries).
 * A dinucleotide and its reverse complement describe the same stack
 * read from the opposite strand, so they share parameters.
 */
export const NN_BY_DINUCLEOTIDE = Object.freeze({
  AA: NN_CANONICAL['AA/TT'],
  TT: NN_CANONICAL['AA/TT'],
  AT: NN_CANONICAL['AT/TA'],
  TA: NN_CANONICAL['TA/AT'],
  CA: NN_CANONICAL['CA/GT'],
  TG: NN_CANONICAL['CA/GT'],
  GT: NN_CANONICAL['GT/CA'],
  AC: NN_CANONICAL['GT/CA'],
  CT: NN_CANONICAL['CT/GA'],
  AG: NN_CANONICAL['CT/GA'],
  GA: NN_CANONICAL['GA/CT'],
  TC: NN_CANONICAL['GA/CT'],
  CG: NN_CANONICAL['CG/GC'],
  GC: NN_CANONICAL['GC/CG'],
  GG: NN_CANONICAL['GG/CC'],
  CC: NN_CANONICAL['GG/CC'],
});

/** Initiation term for a terminal G.C base pair (per duplex end). */
export const INIT_GC = Object.freeze({ dH: 0.1, dS: -2.8 });

/** Initiation term for a terminal A.T base pair (per duplex end). */
export const INIT_AT = Object.freeze({ dH: 2.3, dS: 4.1 });

/** Entropy penalty (cal/(mol*K)) for self-complementary duplexes. */
export const SYMMETRY_DS = -1.4;

/**
 * Look up NN parameters for a top-strand dinucleotide.
 * @param {string} dinucleotide Two uppercase bases, e.g. "CG".
 * @returns {{dH: number, dS: number}} Parameters in kcal/mol and cal/(mol*K).
 */
export function nnParams(dinucleotide) {
  const params = NN_BY_DINUCLEOTIDE[dinucleotide];
  if (!params) {
    throw new RangeError(`No nearest-neighbor parameters for dinucleotide "${dinucleotide}"`);
  }
  return params;
}
