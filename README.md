# melting-curve-sim

DNA melting-temperature (Tm) calculation and melting-curve simulation
in dependency-free JavaScript (Node.js >= 20, ESM, tests via the
built-in `node:test` runner).

It computes Tm with the SantaLucia (1998) unified nearest-neighbor
model — including initiation/symmetry terms, the von Ahsen et al.
(2001) sodium-equivalent salt correction, and strand-concentration
dependence — and places it next to the classic Wallace rule and
GC-content formulas so you can see how far rules of thumb drift. It
also simulates two-state melting curves with HRM-style `-dF/dT` peaks,
analyzes FASTA batches, and compares methods across sequences.

## Background

Tm is the temperature at which half of a DNA duplex population is
dissociated. The nearest-neighbor model sums experimentally measured
enthalpy/entropy contributions (dH/dS) for each adjacent base-pair
stack, so it captures sequence-order effects that composition-only
formulas miss. The unified parameter set of SantaLucia (1998),
derived from 108 oligonucleotide duplexes, is the standard basis for
primer Tm tools. Full derivations, the parameter table, salt-model
choices, and references are in [docs/RESEARCH.md](docs/RESEARCH.md);
equations are summarized in [docs/MODELS.md](docs/MODELS.md).

Key conventions used here:

- `Ct` (`--ct-nM`) is the **total** strand concentration. For
  non-self-complementary duplexes at equal strand concentrations the
  Tm denominator uses `Ct/4`; for self-complementary duplexes it uses
  `Ct` (SantaLucia 1998, Eq. 3).
- Salt: von Ahsen sodium-equivalent concentration (Na+, K+, Tris/2,
  Mg2+ corrected for dNTPs) feeding the SantaLucia entropy correction
  `0.368·(N-1)·ln[Na+]`. Defaults: 50 mM Na+, Ct = 250 nM.
- Curves: exact bimolecular two-state equilibrium for oligos; a
  clearly-labelled domain heuristic for sequences over 80 nt.

## Project structure

```
melting-curve-sim/
├── bin/melting-curve-sim.js   CLI entry point
├── src/
│   ├── params.js              SantaLucia 1998 NN parameter table
│   ├── sequence.js            Validation, composition, reverse complement
│   ├── salt.js                von Ahsen Na-equivalent + entropy salt correction
│   ├── thermo.js              NN dH/dS/dG and Tm
│   ├── methods.js             Wallace rule and GC-content estimators
│   ├── curve.js               Two-state + domain melting curves, -dF/dT
│   ├── fasta.js               Strict FASTA parser
│   ├── format.js              CSV / text-table / number formatting
│   ├── analyze.js             Per-sequence and batch analysis orchestration
│   ├── cli.js                 Subcommands: tm, curve, batch, compare
│   └── index.js               Public library API
├── tests/                     node:test suites (params, sequence, thermo,
│                              methods, curve, fasta+CLI)
├── examples/                  Synthetic FASTA + regenerated real outputs
└── docs/                      RESEARCH.md (sources), MODELS.md (equations)
```

## Usage

```bash
node bin/melting-curve-sim.js tm GCTACGATCGATCGTACGTA
node bin/melting-curve-sim.js tm GCTACGATCGATCGTACGTA --mg-mM 1.5 --dntp-mM 0.2 --json
node bin/melting-curve-sim.js curve GCTACGATCGATCGTACGTA --out curve.csv
node bin/melting-curve-sim.js batch examples/oligos.fasta --format json
node bin/melting-curve-sim.js compare AATTAATTAATTAATTAA GCTACGATCGATCGTACGTA GCGCGCGCGCGCGCGCGCGC
```

Buffer options for every subcommand: `--na-mM`, `--k-mM`, `--tris-mM`,
`--mg-mM`, `--dntp-mM`, `--ct-nM`. Curve options: `--from`, `--to`,
`--step`, `--mode auto|two-state|domain`, `--domain-size`.

As a library:

```js
import { analyzeSequence, meltingCurve, summarizeCurve } from 'melting-curve-sim';

const result = analyzeSequence('GCTACGATCGATCGTACGTA', { conditions: { mgMm: 1.5 } });
console.log(result.nearestNeighbor.tmC);
const summary = summarizeCurve(meltingCurve('GCTACGATCGATCGTACGTA').points);
console.log(summary.tmFromCurveC, summary.derivativePeakC);
```

## Example output (real runs)

All outputs below were produced by actually running the CLI on the
synthetic example sequences; regenerate them with
`node examples/run-examples.mjs`.

`tm` for the synthetic balanced 20-mer `GCTACGATCGATCGTACGTA`
(default conditions):

```
Sequence:            GCTACGATCGATCGTACGTA
Length:              20 nt
GC content:          50.00% (A=5 C=5 G=5 T=5)
Self-complementary:  no
Na-equivalent:       50.000 mM (von Ahsen 2001)
Ct (total strands):  250 nM

Nearest-neighbor (SantaLucia 1998 unified):
  dH:                -160.000 kcal/mol
  dS (1 M NaCl):     -436.000 cal/(mol*K)
  dS (salt-corr.):   -456.946 cal/(mol*K)
  dG37 (salt-corr.): -18.278 kcal/mol
  Tm:                53.44 C

Simple methods (delta vs nearest-neighbor):
  Wallace rule:      60.00 C (6.56 C)
  GC basic:          51.78 C (-1.66 C)
  GC salt-adjusted:  46.65 C (-6.79 C)
```

`curve` summary for the same oligo (CSV in
`examples/output-curve.csv`, 161 points from 20 °C to 100 °C):

```
Curve model:         two-state
Tm (nearest-neigh.): 53.44 C
Tm (curve 50%):      53.44 C
-dF/dT peak:         54.00 C (peak 0.12826 /C)
Transition width:    8.71 C (10% to 90% melted)
```

`batch` over `examples/oligos.fasta` (`examples/output-batch.csv`):

```
id,length,gc_percent,tm_nn_c,tm_wallace_c,tm_gc_basic_c,tm_gc_salt_adj_c,dh_kcal_mol,dg37_kcal_mol,self_complementary
synth_at_rich_18,18,0,29.46,36,27.54,22.4,-124.1,-7.13,false
synth_balanced_20,20,50,53.44,60,51.78,46.65,-160,-18.278,false
synth_gc_rich_20,20,100,80.08,80,72.28,67.15,-193.2,-32.931,true
synth_reference_28,28,50,61.92,84,61.39,56.3,-222.9,-26.803,false
synth_long_160,160,50,77.85,480,81.2,76.18,-1372.2,-169.07,true
```

Note the Wallace column: 84 °C for the 28-mer and an absurd 480 °C
for the 160-mer — the rule is only a short-oligo heuristic, which is
exactly why this project reports it next to the NN result.

## Validation

- `npm test` — 38 tests, all passing (`node --test`).
- Hand calculation encoded as a test: for `CGTTGA` (the duplex in
  SantaLucia's Fig. 1), steps CG+GT+TT+TG+GA plus G·C and A·T
  initiation terms give dH = -41.2 kcal/mol, dS = -115.4 cal/(mol·K),
  dG37 = -5.409 kcal/mol.
- Cross-check: Biopython's documentation reports Tm_NN = 60.32 °C for
  `CGTTCCAAAGATGTGGGCATGAGCTTAC` (50 mM Na+, 50 nM per strand, Allawi
  & SantaLucia 1997 table). This project gives 61.01 °C at matched
  concentration with the 1998 unified table — agreement within
  1.5 °C, with the residual explained by the different (related)
  parameter sets. See docs/RESEARCH.md §6.
- Curve invariants tested: monotone melted fraction, 50% crossing
  equal to analytic Tm, `-dF/dT` peak at Tm, fraction duplex = 0.5 at
  Tm for both self- and non-self-complementary sequences.

## Design decisions

- **Zero dependencies.** Only the Node standard library; the test
  runner is `node:test`. The science is arithmetic, so nothing else
  is needed.
- **Exact bimolecular curve instead of a logistic shortcut.** Solving
  `q = f/(1-f)^2` makes the curve's 50% point coincide with the
  analytic Tm by construction, and matches the equilibrium the Tm
  equation is derived from.
- **Strict input validation.** Only A/C/G/T are accepted; ambiguous
  IUPAC codes, empty sequences, and non-positive concentrations throw
  descriptive errors rather than silently producing numbers.
- **CLI returns values, bin prints.** `src/cli.js` `main()` returns
  `{exitCode, stdout, stderr}` with injectable file IO, so CLI
  behavior is unit-tested without spawning processes.
- **Honest long-sequence handling.** The domain model is labelled a
  heuristic everywhere it appears; it is not a partition-function
  calculation (see Limitations).

## Limitations & future work

- Watson-Crick DNA/DNA duplexes only: no mismatches, dangling ends,
  RNA, or modified bases (parameter sets exist in the literature,
  e.g. Allawi & SantaLucia 1997 for G·T mismatches, but are out of
  scope here).
- Salt model is SantaLucia-entropy + von Ahsen Na-equivalent, not the
  Owczarzy (2004/2008) corrections used by IDT; expect small
  differences vs vendor calculators even at matched conditions.
- No secondary-structure (hairpin/dimer) prediction, no DMSO/formamide
  correction, no polymerase-specific annealing-temperature rules.
- Long-sequence curves use the domain heuristic, not a
  Poland-Scheraga partition function; do not use them for
  quantitative HRM genotyping predictions.
- Future work: Owczarzy salt corrections as an option, mismatch
  parameters, partition-function melting for long amplicons, and
  plotting output (SVG) for curves.

## License

MIT — see [LICENSE](LICENSE).
