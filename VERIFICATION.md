# Verification of Universal Gaussian replacement and quantum Brascamp–Lieb inequalities

Version 1.0, 27 December 2026

The proofs in the paper are analytic. The accompanying program checks finite examples and identities used in those proofs. No part of the paper is claimed to have a proof-assistant certificate.

## Reproduction

Run the following commands in the directory containing the source and checks.

```text
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
python checks.py
```

The typeset version uses XeLaTeX, Times New Roman and TeX Gyre Termes Math. The source is self-contained apart from the fonts and the TeX packages listed in its preamble. The checks were run with Python 3.12.14 and NumPy 2.3.5. They use fixed random seeds and require no data files. The recorded output is in `checks.txt`. Last digits of floating-point results may vary by platform.

## Scope of the checks

- Sections 5 and 6 use a change of weights and a transfer formula for thermal defects. The program checks 90 scalar logarithmic-mean identities and 150 Weyl tests for three independent inputs through channels with real gains. The tests use displaced thermal mixtures. It also compares the generator pairing with the defect sum on 54 rotated thermal examples using 58 levels and accounting for the boundary commutator.
- Sections 2 and 9 use two simultaneous rank counts. In 100 examples the program compares the rank sum with the greatest exponent among the nonzero integral minors. It checks all three output determinants in the squeezing example at four values of the scale.
- Section 10 constructs a phase with prescribed covariance increment. For a mixture of three coherent states the program computes the Gram matrix and the linear constraints from Gaussian Fourier moments, then checks 12 choices of frequency and increment.
- Section 14 compares two memory criteria. The program evaluates the divergence of a two-level perturbation at five parameter values using 70-decimal-digit arithmetic. It checks the three-term separable decomposition, the two signs of the complex covariance by interpolation, 2,100 resolvent inequalities for 100 weighted channel families and the integral formula for the Gibbs matrix. It compares the one-memory-mode Schur expansion with direct entropy differences at three positive occupations and evaluates its normalized coefficient down to an occupation of `1e-30`.
- Section 15 converts a classical register into displaced vacuum modes. The program compares the encoded symplectic spectrum with the hybrid entropy in nine correlated examples at three scales. At the largest scale, 10,000, the absolute residual after subtracting the logarithmic term and the constant is below `1e-6` in each case.

Compactness, selection, infinite-dimensional limits, the operational coding theorem and the asserted optimality statements rely on the proofs in the manuscript. The code does not construct the simultaneous Borel assignment.
