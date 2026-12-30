# Counterexamples to the Spectrum Problem for Integral Group Rings (Order 231, Two-Prime Order 225, Rank-8 Order 165, and Fixed-Field Families)

Qian Peng and Peiwei Wu · v1.2.0 · 2026-12-30

[Manuscript](main.tex) · [Verifier](verify.py) · [Repository](https://github.com/zxcipo753/counterexample-order-231-spectrum-problem-integral-group-rings) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25750529)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

Each group below lacks the indicated order, although its augmentation-one integral units contain it.

| Order | Simple group | Absolute rank | Result |
| --- | --- | ---: | --- |
| $231=3\cdot7\cdot11$ | $\mathrm{P}\Omega^+_{18}(Q_2)$ | 9 | Theorem 1 |
| $225=3^2\cdot5^2$ | $\mathrm{P}\Omega^-_{26}(Q_1)$ | 13 | Theorem 2 |
| $165=3\cdot5\cdot11$ | $\mathrm{P}\Omega^-_{16}(Q_2)$ | 8 | Theorem 2 |

Here $Q_1=15037\cdot2^{256}+1$ and $Q_2=14131\cdot2^{256}+1$ are primes. The order-225 example answers the universal two-prime question negatively with both exponents equal to two. Sections 9.4–9.7 explain the quotient action and induced correction at a repeated prime.

Theorem 3 increases the rank at each fixed field to obtain infinitely many missing orders, each with every proper divisor present. Each added block introduces a new prime. Proposition 14.1 gives a rank minimum only within its specified class of orthogonal sign constructions.

## Changes in v1.2.0 on 2026-12-30

This minor proof revision follows v1.1.1. The [first release, v1.0.0](https://doi.org/10.5281/zenodo.25750530), and the manuscript are dated December 29, 2026. The field certificates, power rows, graph coefficients and local and integral constructions are unchanged.

Sections 6 and 11 now treat the first part of a partition as a variable. After the other parts are fixed, interpolation of the first Weyl row gives polynomials with periodic coefficients. Adding signed traces before bounding these coefficients retains cancellation. A one-sided Ramanujan bound treats all cyclic characters together. Fixing the 3-part sharpens it on the remaining short lists.

| Order | Signed rays | Individual weights before cutoff | Require the 3-part | Full Fourier weights | Numerators | Sharp $\min N_j/\Delta$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 231 | 1,233 | 69 | 62 | 10 | 80 | $211/1235$ |
| 225 | 2,863 | 896 | 25 | 10 | 90 | $15/52$ |
| 165 | 277 | 48 | 23 | 9 | 72 | $6/17$ |

The full Fourier calculation falls from 30,388 partitions and 259,993 numerators to **29 partitions and 242 numerators**. The bounds still use finite calculations. In rank thirteen, three preliminary lists of 25,724, 37,245 and 5,821 tails are tested by label set, with overlaps. Their retained union gives the 2,863 signed rays. The verifier compares both determinant formulas at every label for all 1,013 individual weights.

The minima now hold globally for even size above two in rank nine and for both parities above size three in ranks thirteen and eight. The respective equality cases, given by partition and character order, are $((3,3,2),3)$, $((4),15)$ and $((4),165)$. The manuscript lists the small exceptions explicitly.

## Reproduction

From this source directory use Python 3.8 or later with the standard library.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The verifier takes no input. It checks prime certificates, signed orbits, graphs, powers, local bounds, the correction sums $-24,10$ and centers $8/25,-2/9$, and the Weyl inequalities in exact arithmetic. It also tests eight subsets of added blocks per field and rejects the 140 rank-six constraints. The paper proves the character estimates, projective splittings, integral descent and unbounded extension. Sections 7.4 and 12 specify units by terminating searches.

## Related work and formalization

The [order-nine preprint](https://doi.org/10.5281/zenodo.25752313) treats rational conjugacy in a group that contains elements of order nine. The separate [v1.1.1 release](https://github.com/zxcipo753/counterexample-order-231-spectrum-problem-integral-group-rings/releases/tag/v1.1.1) provides the Lean 4 companion archive `Spectrum-lean4-stage1-v111.tar.gz` (see `SCOPE.md` inside that archive; its historical companion script `check_fourier.py` checked the earlier v1.1.1 Weyl lists). This v1.2.0 source distribution contains no Lean archive; the compressed 29-weight / 242-numerator Weyl certificates are verified in `verify.py`.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
