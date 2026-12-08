# Research notes: models, parameters, and sources

This document records where every number and formula in
`melting-curve-sim` comes from. Claims are tied to the sources in the
References section; nothing here is presented as measured by this
project.

## 1. Why nearest-neighbor?

The melting temperature Tm is defined as the temperature at which half
of the strands are double-helical and half are random-coil [1]. The
nearest-neighbor (NN) model assumes duplex stability is the sum of
contributions from each adjacent base-pair stack, so sequence *order*
matters, not just base composition [1]. Breslauer et al. (1986)
reported the first complete thermodynamic library of the 10
Watson-Crick NN interactions from calorimetric studies and showed a
duplex can be treated as the sum of its NN interactions [2].
SantaLucia (1998) reconciled seven laboratories' parameter sets and
showed a single "unified" set derived from 108 oligonucleotide
duplexes describes both polymer and oligomer thermodynamics [1].
Allawi & SantaLucia (1997) extended the framework to internal G.T
mismatches and presented refined Watson-Crick parameters [3]; this
project implements Watson-Crick duplexes only (no mismatches).

## 2. Parameters used (SantaLucia 1998, Table 2)

Unified NN parameters in 1 M NaCl [1], implemented in `src/params.js`
(dH in kcal/mol, dS in cal/(mol·K)):

| Stack | dH | dS | | Stack | dH | dS |
|---|---:|---:|---|---|---:|---:|
| AA/TT | -7.9 | -22.2 | | GA/CT | -8.2 | -22.2 |
| AT/TA | -7.2 | -20.4 | | CG/GC | -10.6 | -27.2 |
| TA/AT | -7.2 | -21.3 | | GC/CG | -9.8 | -24.4 |
| CA/GT | -8.5 | -22.7 | | GG/CC | -8.0 | -19.9 |
| GT/CA | -8.4 | -22.4 | | Init. terminal G·C | 0.1 | -2.8 |
| CT/GA | -7.8 | -21.0 | | Init. terminal A·T | 2.3 | 4.1 |

Plus a symmetry correction of dS = -1.4 cal/(mol·K) for
self-complementary duplexes [1]. Initiation terms are applied once
per duplex end according to the terminal base pair [1].

Total thermodynamics and Tm (SantaLucia 1998, Eq. 3) [1]:

```
dH = sum(dH steps) + initiation terms
dS = sum(dS steps) + initiation terms (+ symmetry if self-complementary)
Tm(K) = dH*1000 / (dS_salt + R * ln(Ct / x))
```

with R = 1.987 cal/(mol·K), Ct the total strand concentration, x = 4
for non-self-complementary duplexes at equal strand concentrations and
x = 1 for self-complementary duplexes [1]. dG at temperature T is
dH - T·dS [1].

## 3. Salt corrections

NN parameters are measured at 1 M NaCl, so a correction is required
for other buffers. This project combines two published corrections,
following the combination documented for Biopython's
`Bio.SeqUtils.MeltingTemp` [4]:

1. **von Ahsen et al. (2001) sodium-equivalent concentration** folds
   K+, Tris, Mg2+, and dNTPs into one monovalent-equivalent value
   (all mM): `[Na_eq] = [Na+] + [K+] + [Tris]/2 + 120*sqrt([Mg2+]-[dNTPs])`,
   with the Mg2+ term dropped when `[dNTPs] >= [Mg2+]` [4].
2. **SantaLucia (1998) entropy correction** (Biopython salt-correction
   method 5): `dS([Na+]) = dS(1 M) + 0.368*(N-1)*ln[Na+]`, with
   [Na+] in mol/L [1][4]. Here [Na+] is the von Ahsen [Na_eq].

Known limitation: IDT's OligoAnalyzer instead uses the Owczarzy
et al. (2004, 2008) corrections and switches between monovalent and
divalent forms at a Mg2+/Na+ ratio threshold [5]. Results from this
project will therefore differ from IDT/NEB outputs by small amounts
even at nominally identical conditions, because the salt models and
default conditions differ between tools [6]. Always compare Tm values
computed under one consistent model and condition set.

## 4. Simple comparison methods

- **Wallace rule**: Tm = 2·(A+T) + 4·(G+C), a rule of thumb for short
  primers that ignores order, salt, and concentration [4].
- **GC basic**: Tm = 64.9 + 41·(#GC - 16.4)/N.
- **GC salt-adjusted**: Tm = 81.5 + 0.41·(%GC) - 675/N +
  16.6·log10[Na_eq], the Marmur & Doty / Schildkraut & Lifson lineage
  formula tabulated as Tm_GC valueset 3 in the Biopython documentation
  [4], evaluated at the von Ahsen [Na_eq].

The Biopython documentation's own example shows how far the Wallace
rule can drift: for `CGTTCCAAAGATGTGGGCATGAGCTTAC` it reports
Wallace = 84.00 °C vs NN = 60.32 °C [4]. This project reproduces that
contrast (see README) and uses it as a regression test.

## 5. Melting-curve model

### Two-state model (oligos)

For short duplexes, melting is commonly treated as a two-state
transition: each duplex is either fully formed or fully dissociated,
with no partially melted intermediates [1][5]. IDT's OligoAnalyzer
likewise estimates Tm from a nearest-neighbor two-state model for
short DNA duplexes [5].

This project solves the bimolecular equilibrium A + B <-> AB exactly
for equal strand concentrations: with K = exp(-dG°/RT) and
f = fraction duplex, K·(Ct/2) = f/(1-f)^2, giving
f = 2q/(2q + 1 + sqrt(4q + 1)) for q = K·Ct/2 (and q = 2·K·Ct for
self-complementary duplexes). By construction f = 0.5 exactly at the
analytic NN Tm, which the tests verify. The van't Hoff relation
between dG°, K, and temperature underlies this construction; recent
reassessment work emphasizes that van't Hoff analysis is only as good
as the assumed number of states [7].

The derivative trace -dF/dT (F = fraction duplex, a fluorescence
proxy) is reported because qPCR/HRM melt peaks are read that way: the
negative derivative of fluorescence vs temperature peaks at the Tm
[8].

### Domain approximation (longer sequences) — heuristic

SantaLucia (1998) notes that natural polymers with heterogeneous
sequences melt through many stable intermediate states (non-two-state)
and accurate prediction requires a statistical-mechanical partition
function [1]. This project does **not** implement a partition-function
(Poland-Scheraga style) model. For sequences longer than 80 nt in
auto mode it uses a transparent heuristic instead: split the sequence
into contiguous domains, give each domain a concentration-independent
Tm = dH/dS (the polymer limit [1]), melt each domain as an
independent two-state unit, and length-weight the average. This can
reveal multi-domain shoulders but is not quantitatively predictive
for HRM genotyping; the CLI labels it "heuristic" in its output.

## 6. Validation strategy

- Parameter table checked value-by-value against SantaLucia (1998)
  Table 2, and dG37 re-derived from dH/dS against Table 1 [1].
- Hand calculation for `CGTTGA` (the duplex in SantaLucia's Fig. 1):
  steps CG, GT, TT, TG, GA plus one G·C and one A·T initiation term
  give dH = -41.2 kcal/mol, dS = -115.4 cal/(mol·K),
  dG37 = -5.409 kcal/mol; encoded as a test.
- Cross-check against the Biopython documentation example
  (60.32 °C at 50 mM Na+, 50 nM per strand): this project gives
  61.01 °C under matched concentration. The residual difference is
  expected because Biopython's default table is Allawi & SantaLucia
  (1997), a close relative of — not identical to — the 1998 unified
  set [3][4]. The test asserts agreement within 1.5 °C rather than
  exact equality, and this document states why.
- Curve invariants: monotone 0 -> 1 melted fraction, 50% crossing
  equal to analytic Tm, -dF/dT peak at Tm, f(Tm) = 0.5.

## References

1. SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and
   oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl.
   Acad. Sci. USA* 95(4):1460-1465.
   https://pmc.ncbi.nlm.nih.gov:443/articles/PMC19045/
2. Breslauer, K. J., Frank, R., Blocker, H., & Marky, L. A. (1986).
   Predicting DNA duplex stability from the base sequence. *Proc.
   Natl. Acad. Sci. USA* 83(11):3746-3750.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC323600/
3. Allawi, H. T., & SantaLucia, J. Jr. (1997). Thermodynamics and NMR
   of internal G·T mismatches in DNA. *Biochemistry* 36(34):10581-10594.
   https://www.researchgate.net/publication/13953896_Thermodynamics_and_NMR_of_internal_GT_mismatches_in_DNA
4. Biopython 1.81 documentation, `Bio.SeqUtils.MeltingTemp` (Tm_Wallace,
   Tm_GC valuesets, salt corrections incl. von Ahsen et al. 2001
   sodium-equivalent formula and SantaLucia 1998 entropy correction).
   https://biopython.org/docs/1.81/api/Bio.SeqUtils.MeltingTemp.html
5. Integrated DNA Technologies, OligoAnalyzer definitions and physical
   models (nearest-neighbor two-state Tm; Owczarzy salt corrections).
   http://www2.idtdna.com/Calc/Analyzer/Home/Definitions
6. ProteinIQ, Oligo analyzer comparison: IDT, Primer3, NEB and others
   (documents differing parameter sets, salt models, and defaults
   across calculators).
   https://proteiniq.io/guides/oligo-analyzer-comparison
7. Best practice for improved accuracy: a critical reassessment of
   van't Hoff analysis of melt curves. *Biophys. J.* 2022.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC9247556/
8. Analysis of HIV using a high resolution melting (HRM) diversity
   assay (melting peaks as -dFluorescence/dT vs temperature).
   https://journals.plos.org/plosone/article/figures?id=10.1371/journal.pone.0051359
