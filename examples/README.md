# Examples

All sequences in `oligos.fasta` are **synthetic** — invented for this
project and labelled as such in their FASTA headers, except
`synth_reference_28`, which is the example sequence used in the
Biopython `Bio.SeqUtils.MeltingTemp` documentation (kept so readers can
cross-check against that documentation).

Regenerate every output by running the real CLI:

```bash
node examples/run-examples.mjs
```

This writes:

| File | Produced by |
|---|---|
| `output-tm.txt` | `melting-curve-sim tm GCTACGATCGATCGTACGTA` |
| `output-curve.csv` | `melting-curve-sim curve GCTACGATCGATCGTACGTA --out output-curve.csv` |
| `output-curve-summary.txt` | summary printed by the curve command above |
| `output-batch.csv` | `melting-curve-sim batch oligos.fasta --out output-batch.csv` |
| `output-compare.txt` | `melting-curve-sim compare <AT-rich> <balanced> <GC-rich>` |

Equivalent manual commands (from the project root):

```bash
node bin/melting-curve-sim.js tm GCTACGATCGATCGTACGTA
node bin/melting-curve-sim.js curve GCTACGATCGATCGTACGTA --out curve.csv
node bin/melting-curve-sim.js batch examples/oligos.fasta
node bin/melting-curve-sim.js compare AATTAATTAATTAATTAA GCTACGATCGATCGTACGTA GCGCGCGCGCGCGCGCGCGC
node bin/melting-curve-sim.js curve GCTACGATCGATCGTACGTA --mg-mM 1.5 --dntp-mM 0.2 --out curve-mg.csv
```
