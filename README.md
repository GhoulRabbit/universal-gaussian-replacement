# Universal Gaussian replacement and quantum Brascamp–Lieb inequalities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

A single Gaussian replacement lowers every Gaussian output entropy. We characterize the finite quantum Brascamp–Lieb inequalities for symplectic marginals without dimension balance.



## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run [checks.py](checks.py) with Python and NumPy. The [scope of the numerical tests](VERIFICATION.md) and the [output](checks.txt) distinguish finite consistency checks from the analytic proofs.

## Problem and version links

[Michael Walter, ICMP 2021, slide 11 (PDF page 19)](https://michaelwalter.info/talks/brascamp_lieb_icmp.pdf#page=19) · [Paper page](https://ghoulrabbit.github.io/universal-gaussian-replacement/) · [Version 1.0](https://github.com/GhoulRabbit/universal-gaussian-replacement/tree/v1.0) · [Citation](CITATION.cff)

When does a weighted sum of entropies of symplectic marginals bound the input entropy up to a finite additive constant? Theorem 2.1 gives a necessary and sufficient test on pairs of subspaces and the sharp Gaussian variational formula for all positive weights. The proof constructs a product-preserving Gaussian replacement of each finite-energy state at fixed entropy and with no larger covariance. The same replacement works for every Gaussian channel and measurement. Applications include a capacity formula for compact compound families of Gaussian channels and a comparison theorem for hybrid systems.

辛子系统的加权熵之和何时能在相差有限常数的意义下控制总熵？定理 2.1 用一对子空间给出任意正权重下的充要条件，最优常数在高斯态上取下确界。每个有限能量输入都可以预先选好一个同熵、协方差不增的高斯替身，所有高斯信道和测量的输出熵同时不增。另给出复合高斯信道的经典容量公式。

Zirun Nie. Universal Gaussian replacement and quantum Brascamp–Lieb inequalities. Preprint, version 1.0, 27 December 2026. https://github.com/GhoulRabbit/universal-gaussian-replacement/tree/v1.0
