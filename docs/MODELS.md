# Model equations at a glance

A compact equation sheet for `melting-curve-sim`. Derivations and
sources are in [RESEARCH.md](RESEARCH.md).

## Nearest-neighbor Tm (SantaLucia 1998)

```
dH = Σ dH(step) + dH(init, 5' end) + dH(init, 3' end)        [kcal/mol]
dS = Σ dS(step) + dS(init, 5' end) + dS(init, 3' end)
     + (-1.4 if self-complementary)                            [cal/(mol·K)]

[Na_eq] = [Na+] + [K+] + [Tris]/2 + 120·sqrt([Mg2+] - [dNTPs])   [mM, von Ahsen 2001]
          (Mg2+ term omitted when [dNTPs] >= [Mg2+])

dS_salt = dS + 0.368·(N - 1)·ln([Na_eq] / 1000)               [SantaLucia 1998]

Tm(K) = dH·1000 / (dS_salt + R·ln(Ct / x)),  R = 1.987 cal/(mol·K)
        x = 4 (non-self-complementary), x = 1 (self-complementary)
        Ct = total strand concentration [mol/L]

dG(T) = dH - T·dS_salt / 1000                                  [kcal/mol]
```

## Simple estimators

```
Wallace:        Tm = 2·(A+T) + 4·(G+C)
GC basic:       Tm = 64.9 + 41·(#GC - 16.4)/N
GC salt-adj.:   Tm = 81.5 + 0.41·(%GC) - 675/N + 16.6·log10([Na_eq]/1000)
```

## Two-state melting curve

```
dG°(T) = dH·1000 - T·dS_salt                                   [cal/mol]
K(T)   = exp(-dG° / (R·T))
q      = K·Ct/2   (non-self-complementary, equal strands)
         2·K·Ct   (self-complementary)
f_duplex = 2q / (2q + 1 + sqrt(4q + 1))        (solves q = f/(1-f)^2)
f_melted = 1 - f_duplex
```

Properties: f_duplex(Tm) = 0.5 exactly; f_melted rises monotonically
0 -> 1; -dF/dT (F = f_duplex) peaks at Tm.

## Domain approximation (heuristic, sequences > 80 nt in auto mode)

```
For each contiguous domain (default 60 bp):
  dH, dS from NN steps only; dS_salt as above
  Tm_domain(K) = dH·1000 / dS_salt        (polymer limit, no Ct term)
  melted_domain(T) = 1 / (1 + exp(-dG°(T)/(R·T)))
f_melted(T) = length-weighted mean of melted_domain(T)
```

This is **not** a partition-function calculation; see RESEARCH.md §5
for the limitation statement.
