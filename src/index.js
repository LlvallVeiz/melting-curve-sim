/**
 * Public API of melting-curve-sim.
 * Import from here when using the package as a library.
 */

export { NN_CANONICAL, NN_BY_DINUCLEOTIDE, INIT_GC, INIT_AT, SYMMETRY_DS, R_CAL, nnParams } from './params.js';
export {
  normalizeSequence,
  reverseComplement,
  isSelfComplementary,
  composition,
  dinucleotideCounts,
} from './sequence.js';
export { DEFAULT_CONDITIONS, resolveConditions, sodiumEquivalentMm, saltCorrectedEntropy } from './salt.js';
export { sumNearestNeighbor, deltaG, tmNearestNeighbor } from './thermo.js';
export { tmWallace, tmGcBasic, tmGcSaltAdjusted, simpleEstimates } from './methods.js';
export {
  fractionDuplexTwoState,
  meltingCurve,
  summarizeCurve,
  splitDomains,
  domainProfile,
} from './curve.js';
export { parseFasta } from './fasta.js';
export { analyzeSequence, analyzeBatch } from './analyze.js';
export { main as cliMain, parseArgs, USAGE } from './cli.js';
