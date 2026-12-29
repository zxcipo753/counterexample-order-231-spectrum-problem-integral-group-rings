# A Counterexample of Order 231 to the Spectrum Problem for Integral Group Rings

Qian Peng and Peiwei Wu · v1.0.0 · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · [Repository](https://github.com/zxcipo753/counterexample-order-231-spectrum-problem-integral-group-rings)

For the prime $Q=14131\cdot 2^{256}+1$ and the split simple group $G=\mathrm{P}\Omega^+_{18}(Q)$, the normalized units of $\mathbb{Z}G$ contain an element of order $231=3\cdot7\cdot11$, while $G$ has no such element. This disproves universal equality of the two spectra. All three pairwise products occur in $G$.

The [paper](main.pdf) proves existence and gives a terminating selection procedure in Section 7.4. It does not tabulate the group-basis coefficients. The two-prime case $p^a q^b$ with $a,b\ge 2$ and the question of rational conjugacy at prime-power order remain separate.

## Reproduction

Run these commands in the repository directory. Verify the supplied files before rebuilding the [LaTeX source](main.tex), since recompilation can change the PDF timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
```

The [verifier](verify.py) requires Python 3.8 or later and only the standard library. It takes no input. It checks the prime certificate, signed orbit sizes, class rows and power congruences, graph subtraction, numerical estimates and nine convex bounds. In the remaining finite range it checks 81,496 Fourier numerators for 10,187 partitions and compares 203,740 character values using two determinant formulas.

The representation theory, local lattice construction and integral descent are proved in the paper. The script does not construct the group table or search for the unit.
