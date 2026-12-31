# Counterexamples to the Spectrum Problem for Integral Group Rings of Finite Simple Groups

Qian Peng and Peiwei Wu · December 29, 2026

[Manuscript](main.tex) · [Verifier](verify.py) · [Repository](https://github.com/zxcipo753/counterexample-order-231-spectrum-problem-integral-group-rings) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25750529)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

Each group below lacks the indicated order, although its augmentation-one integral units contain it.

| Order | Simple group | Absolute rank | Result |
| --- | --- | ---: | --- |
| $231=3\cdot7\cdot11$ | $\mathrm{P}\Omega^+_{18}(Q_2)$ | 9 | Theorem 1 |
| $225=3^2\cdot5^2$ | $\mathrm{P}\Omega^-_{26}(Q_1)$ | 13 | Theorem 2 |
| $165=3\cdot5\cdot11$ | $\mathrm{P}\Omega^-_{16}(Q_2)$ | 8 | Theorem 2 |

Here $Q_1=15037\cdot2^{256}+1$ and $Q_2=14131\cdot2^{256}+1$ are primes. The order-225 example answers the universal two-prime question negatively with both exponents equal to two. Sections 9.4–9.7 explain the quotient action and induced correction at a repeated prime.

An order is **minimally missing** if it occurs in the normalized units, is absent from the group and has every proper divisor present in the group. All three orders above have this property.

## Families of examples

- Theorem 3 gives minimally missing orders with arbitrarily many prime factors over either fixed field. Theorem 4 classifies the attainable ranks for the stated sum of minimal block lengths. Both signs occur at every rank at least 24 over $\mathbb F_{Q_1}$ and at every rank at least 19 over $\mathbb F_{Q_2}$. At most two and three added primes suffice, respectively.
- Corollary 13.3 keeps the rank, sign and order fixed. For $231,225,165$ the extension degree must be coprime to $30,60,20$, respectively, and this suffices.
- Corollary 13.4 gives arbitrarily many minimally missing squarefree orders in one simple group while fixing the characteristic, rank and number of prime divisors. For four prime divisors, rank 11 in minus type or rank 12 in plus type suffices.
- Theorem 5 uses cyclic wreath products, which are nonsimple for a nontrivial top group. It gives the orders $3^2\cdot5^b$ for $b\ge2$ and $3\cdot5^b\cdot11^c$, $3\cdot7^b\cdot11^c$ for $b,c\ge1$. Proposition 13.5 specifies exactly when a wreath product contains the target order.
- Proposition 14.1 gives a rank minimum only within its specified class of orthogonal sign constructions.

## The Weyl inequalities

Sections 6 and 11 treat the first part of a partition as a variable. After the other parts are fixed, interpolation of the first Weyl row gives polynomials with periodic coefficients. Adding signed traces before bounding these coefficients retains cancellation. A one-sided Ramanujan bound treats all cyclic characters together. Fixing the 3-part sharpens it on the remaining short lists.

| Order | Signed rays | Individual weights before cutoff | Require the 3-part | Full Fourier weights | Numerators | Sharp $\min N_j/\Delta$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 231 | 1,233 | 69 | 62 | 10 | 80 | $211/1235$ |
| 225 | 2,863 | 896 | 25 | 10 | 90 | $15/52$ |
| 165 | 277 | 48 | 23 | 9 | 72 | $6/17$ |

Only **29 partitions and 242 numerators** need the full Fourier calculation. In rank thirteen, three preliminary lists of 25,724, 37,245 and 5,821 tails are tested by label set, with overlaps. Their retained union gives the 2,863 signed rays. The verifier compares both determinant formulas at every label for all 1,013 individual weights.

The minima hold globally for even size above two in rank nine and for both parities above size three in ranks thirteen and eight. The respective equality cases, given by partition and character order, are $((3,3,2),3)$, $((4),15)$ and $((4),165)$. The manuscript lists the small exceptions explicitly.

## Reproduction

From this source directory use Python 3.8 or later with the standard library.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The verifier takes no input. It checks prime certificates, signed orbits, graphs, powers, local bounds, the correction sums $-24,10$ and centers $8/25,-2/9$, and the Weyl inequalities in exact arithmetic. It rejects the 140 rank-six constraints. For Section 13 it tests eight subsets of added blocks per field, all rank increments through ten, the reciprocal bounds, all residue classes of the three extension periods and the lengths at the next prime powers.

The paper proves the character estimates, projective splittings, integral descent, the general rank and field assertions and the wreath product argument. Sections 7.4 and 12 specify units by terminating searches. The verification supplied here consists of exact Python calculations.

## Related work

The [companion paper on rational conjugacy at each finite order](https://doi.org/10.5281/zenodo.25752312) treats rational conjugacy across finite orders and includes an order-nine example in a group that contains elements of order nine.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
