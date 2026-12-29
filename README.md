# Counterexamples to the Spectrum Problem for Integral Group Rings (Order 231, Two-Prime Order 225, Rank-8 Order 165, and Fixed-Field Families)

Qian Peng and Peiwei Wu · v1.1.1 · December 29, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verifier](verify.py) · [Repository](https://github.com/zxcipo753/counterexample-order-231-spectrum-problem-integral-group-rings)  
[Zenodo concept DOI 10.5281/zenodo.25750529](https://doi.org/10.5281/zenodo.25750529) · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

The spectrum problem asks whether every finite order of an augmentation-one unit of $\mathbb{Z}G$ occurs in the finite group $G$. The paper proves that each group below lacks the indicated order although its normalized integral units contain it.

| Missing order | Simple group | Absolute rank | Result |
| --- | --- | ---: | --- |
| $231=3\cdot7\cdot11$ | $\mathrm{P}\Omega^+_{18}(Q_2)$ | 9 | Theorem 1 |
| $225=3^2\cdot5^2$ | $\mathrm{P}\Omega^-_{26}(Q_1)$ | 13 | Theorem 2 |
| $165=3\cdot5\cdot11$ | $\mathrm{P}\Omega^-_{16}(Q_2)$ | 8 | Theorem 2 |

Here $Q_1=15037\cdot 2^{256}+1$ and $Q_2=14131\cdot 2^{256}+1$ are primes. The [original order-231 paper and certificate](https://doi.org/10.5281/zenodo.25750530) disprove general spectrum equality. The order-225 example answers the universal two-prime question negatively with both exponents equal to two. Sections 9.4–9.7 explain why the repeated prime requires a quotient action and an induced correction.

Theorem 3 gives infinitely many missing orders at each of the two fixed fields by increasing the rank of the minus group. Every proper divisor occurs in the corresponding group. The added blocks introduce new prime divisors. The rank-eight minimum in Proposition 14.1 applies only to the stated class of orthogonal sign constructions.

A separate [December 29, 2026 preprint on order nine](https://doi.org/10.5281/zenodo.25752313) concerns rational conjugacy in a group that already contains elements of order nine.

## Lean 4 companion

The companion archive `Spectrum-lean4-stage1-v111.tar.gz` contains the Lean 4 sources, theorem statements, exported proofs and verification records. Its `SCOPE.md` maps the 25 numbered results to the formal statements. Propositions 2.1 and 8.1 are proved in full, 14 results have partial proofs or calculations and nine remain open in Lean. The formal proofs cover the group exclusion for every admissible extension in Theorem 3. The integral unit constructions and the occurrence of all proper divisors remain outside the formalization.

## Reproducing the calculations

Use Python 3.8 or later with the standard library and Tectonic. From the directory containing these files, check the distributed PDF before rebuilding it, since a new build can change its timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
```

The script takes no input. It checks the field certificates, signed orbit sizes, graph coefficients, power rows, local bounds and finite character inequalities with exact arithmetic.

| Order | Final weights | Fourier numerators | Second determinant comparisons |
| --- | ---: | ---: | ---: |
| 231 | 10,187 | 81,496 | 203,740 |
| 225 | 16,889 | 152,001 | 21,888 |
| 165 | 3,312 | 26,496 | 3,510 |

At order 231 the second determinant is tested throughout the finite range. At the other two orders it is tested for all final weights of size at most ten and every 53rd final weight in lexicographic order starting at index zero. For order 225 the verifier recovers the identity sums $-24$ and $10$ and hence the centers $8/25$ and $-2/9$ of the correction bounds in equation (27). It also tests eight choices of added blocks per field and rejects all solutions of the 140 constraints for the conditional rank-six exclusion.

The verifier checks the Fourier inequalities for every final weight in the table. The sampling rule applies only to the second determinant formula. A separate Python check in the companion (`check_fourier.py`) compares the two formulas at all 810,672 weight and label pairs for 225 and all 59,616 for 165. It uses the same weight selection and determinant routine.

The paper proves the character estimates, projective splittings, integral descent and arbitrary-rank extension. Sections 7.4 and 12 give terminating selection procedures. The verifier does not enumerate the coefficients of the units.
