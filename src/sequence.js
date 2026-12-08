/**
 * DNA sequence validation, normalization, and composition analysis.
 * Only the four canonical DNA bases (A, C, G, T) are accepted; ambiguous
 * IUPAC codes are rejected explicitly because the NN parameter set used
 * here has no values for them.
 */

const VALID_BASES = new Set(['A', 'C', 'G', 'T']);
const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C' };

/**
 * Normalize a raw sequence string: strip whitespace, uppercase, validate.
 * @param {string} raw User-supplied sequence.
 * @returns {string} Normalized uppercase ACGT sequence.
 * @throws {TypeError} If input is not a string.
 * @throws {RangeError} If the sequence is empty or contains invalid bases.
 */
export function normalizeSequence(raw) {
  if (typeof raw !== 'string') {
    throw new TypeError(`Sequence must be a string, got ${typeof raw}`);
  }
  const seq = raw.replace(/\s+/g, '').toUpperCase();
  if (seq.length === 0) {
    throw new RangeError('Sequence is empty');
  }
  for (let i = 0; i < seq.length; i += 1) {
    if (!VALID_BASES.has(seq[i])) {
      throw new RangeError(
        `Invalid base "${seq[i]}" at position ${i + 1}; only A, C, G, T are supported`,
      );
    }
  }
  return seq;
}

/**
 * Require a minimum length for nearest-neighbor calculations.
 * @param {string} seq Normalized sequence.
 * @param {number} [minLength=2] Minimum number of bases.
 * @returns {string} The sequence, unchanged.
 */
export function requireMinLength(seq, minLength = 2) {
  if (seq.length < minLength) {
    throw new RangeError(
      `Sequence length ${seq.length} is too short; nearest-neighbor analysis needs at least ${minLength} bases`,
    );
  }
  return seq;
}

/**
 * Reverse complement of a normalized DNA sequence.
 * @param {string} seq Normalized sequence.
 * @returns {string} Reverse complement.
 */
export function reverseComplement(seq) {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i -= 1) {
    out += COMPLEMENT[seq[i]];
  }
  return out;
}

/**
 * Whether a sequence is self-complementary (equal to its reverse complement).
 * @param {string} seq Normalized sequence.
 * @returns {boolean} True if palindromic in the duplex sense.
 */
export function isSelfComplementary(seq) {
  return seq === reverseComplement(seq);
}

/**
 * Base composition of a normalized sequence.
 * @param {string} seq Normalized sequence.
 * @returns {{length: number, counts: {A: number, C: number, G: number, T: number},
 *   fractions: {A: number, C: number, G: number, T: number},
 *   gcPercent: number, atPercent: number, purinePercent: number}}
 *   Counts, fractions (0-1), and percentages (0-100).
 */
export function composition(seq) {
  const counts = { A: 0, C: 0, G: 0, T: 0 };
  for (const base of seq) counts[base] += 1;
  const length = seq.length;
  const fractions = {
    A: counts.A / length,
    C: counts.C / length,
    G: counts.G / length,
    T: counts.T / length,
  };
  return {
    length,
    counts,
    fractions,
    gcPercent: ((counts.G + counts.C) / length) * 100,
    atPercent: ((counts.A + counts.T) / length) * 100,
    purinePercent: ((counts.A + counts.G) / length) * 100,
  };
}

/**
 * Count occurrences of each top-strand dinucleotide step.
 * @param {string} seq Normalized sequence.
 * @returns {Map<string, number>} Dinucleotide -> occurrence count.
 */
export function dinucleotideCounts(seq) {
  const counts = new Map();
  for (let i = 0; i < seq.length - 1; i += 1) {
    const di = seq.slice(i, i + 2);
    counts.set(di, (counts.get(di) ?? 0) + 1);
  }
  return counts;
}
