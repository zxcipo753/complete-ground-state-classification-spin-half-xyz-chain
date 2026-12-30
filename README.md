# Complete Classification of Locally Stable Ground States and GNS Spectral Gaps for the Two-Sided Spin-Half XYZ Chain

Qian Peng and Peiwei Wu  
December 30, 2026 · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/complete-ground-state-classification-spin-half-xyz-chain)

Revision v1.1.1 adds a partial Lean 4 companion to the [v1.1.0 manuscript](https://doi.org/10.5281/zenodo.25777031). The [concept DOI](https://doi.org/10.5281/zenodo.25769058) links the published versions.

## Lean 4 companion

The Stage 1 archive `XYZ-lean4-stage1-v111.tar.gz` contains 166 named theorems. They include local Ising tests, finite Baxter row identities, twisted shift eigenvectors, conditional strip and spectral estimates, and a two-channel reduction at a threshold. Five dimer and triangle identities are supplementary. **All nine numbered results remain partial (0/9 fully formalized).** The analytic estimates, the construction of the infinite-volume dynamics and the passage to the physical spectra still rely on the paper.

After extraction, see `SCOPE.md` for the hypotheses and remaining steps for each result. The archive's `check_bundle.py` checks the stored records and file hashes against this revision when given the path to `main.tex`. It does not run a proof checker.

## Ground states on the line

For the zero-field interaction
$$
 H=-\sum_{j\in\mathbb Z}(J_xX_jX_{j+1}+J_yY_jY_{j+1}+J_zZ_jZ_{j+1}),
$$
the ground-state inequality is $\omega(A^*[H,A])\geq 0$ for every local matrix $A$. The Pauli matrices have eigenvalues $\pm 1$. The spectral edge is measured above the entire GNS kernel.

Theorem 1.1 lists all pure ground states. Their weak-star closed convex hull gives every locally stable state. To read the table, permute the axes and rotate the odd sites as in Section 1 to obtain $R(x,y,1)$ with $R>0$ and $1\geq x\geq \lvert y\rvert$.

| Reduced parameters | Pure states | Positive spectral edge |
| --- | --- | --- |
| $1>x>\lvert y\rvert$ | Two ordered bulk states | $2sD_*$ |
| $0<x<1$ and $y=-x$ | Two rotated antiferromagnetic states | $2sD_*$ at $P=\infty$ |
| $0<x<1$ and $y=x$ | Both poles and all rays in either oriented wall kernel | $4R(1-x)$ |
| $x=y=0$ | Both poles and all rays in either classical wall space | $4R$ |
| $x=1$ and $-1\leq y<1$ | A unique pure state with simple GNS zero | $0$ |
| $x=y=1$ | Aligned products in all spin directions | $0$ |

At zero coupling every state qualifies and there is no positive spectrum. Sections 4 and 10 give the parameters and the scale of the bulk edge. Sections 2–10 use the half-Hamiltonian before the additional rescaling by $s$ in the transfer calculation. The table restores Pauli units. For example, the easy-axis wall gap at $(4,4,5)$ is $4$. The free massive line gives $4(Z_0-X_0)$.

In the first two rows the positive edge belongs to the continuous spectrum. In both gapless rows the full spectrum is $[0,\infty)$.

## Reading the proof

- Sections 2 and 3 recover the [ferromagnetic classification](https://doi.org/10.4310/ATMP.1998.v2.n3.a4) and the [four-sector gap](https://doi.org/10.1023/A:1007351803403).
- Sections 4–10 and Appendix A control the periodic doublet, the twisted one-wall band, the allowed tails, the one-site polarization and the two mechanisms for the bulk edge. Appendix B compares energy conventions.
- Section 11 treats $J_x=J_y=J>0$ and $-1\leq J_z/J<1$, including the known free point. The proof allows arbitrary local competitors, including charged and nonperiodic ones. It gives no rate for finite windows and no tent response bound.
- Theorem 12.1 treats the first two rows on compact parameter sets at $R=1$. For each fixed period and exponential decay rate, sufficiently small interactions preserving spin reversal by $X$ leave exactly two pure locally stable states, even when competitors have no imposed periodicity. The common gap changes by at most a constant times the interaction norm.
- Theorem 12.2 shows that weakening one bond by a small fraction $t>0$ pins interfaces of both orientations. The binding energy is asymptotic to $(m+|\beta|)^2t^2/(4\alpha)$, where $m$ is the minimum one-wall energy and $\alpha$ is the quadratic coefficient of its dispersion. Corollary 12.3 counts all levels below the interface continuum for a fixed local reversal-invariant defect at sufficiently small coupling. The exact test uses the perturbed matrix at threshold, including when the first-order test is inconclusive.

For $-1<u=J_z/J<1$ the only result imported from [Peng and Wu, *Gibbs measures and spontaneous polarization in the symmetric eight-vertex model*](https://doi.org/10.5281/zenodo.25769011) is uniqueness of the full-plane arrow Gibbs law at positive critical weights, with no symmetry assumption (opening Theorem, item 1). Section 11.2 obtains the row norm lower bound directly from finite elliptic matrices. Sections 11.3 and 11.4 use arrow uniqueness to identify a conditioned row and to prove purity. The zero-weight endpoint $u=-1$ uses the [square-lattice random-cluster continuity theorem](https://doi.org/10.1007/s00220-016-2759-8).

[Li and Zou, Lemmas XI.9–XI.10](https://arxiv.org/abs/2611.06528) give a quantitative exact-marginal construction. [Section 8.3 of *Periodic gaps, bulk uniqueness and boundary stability in quantum spin chains*](https://github.com/LUOLINGc325/EDGE-Public/blob/e3abadc15d8c68c79dcc1ee24cc76395e9fd575a/papers/spin-one-bulk-uniqueness/paper.md) applies it to two buffers under a uniform periodic gap. Section 11.5 gives an independent vectorization argument and uses [universal recovery for partial trace](https://doi.org/10.1007/s00023-018-0716-0) to handle arbitrary locally stable states without assuming a gap or translation invariance.

## Reproduction

The article is self-contained as a LaTeX source file with an embedded bibliography. Compile `main.tex` with Tectonic. The companion program uses only the Python standard library.

~~~sh
python3 -B -W error verify.py
~~~

If the distribution includes `SHA256SUMS.txt`, check the files before rebuilding. A fresh PDF can differ in its build metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

Given the local first derivatives in units of $b$, the program checks the shift-removed insertion identity for $H_{N,p}+NI$ exactly in 16 cases. The other exact checks cover 64 commutators, eight torus rotations, the midpoint gauge at both vertex parities, the kink projectors, the endpoint flux, 4,088 move-orbit labels and both eliminations on 36 vector recurrences. The loop test enumerates all turn assignments on the $2\times4$ and $4\times4$ tori. The latter gives genus counts 45,107 and 20,429 and a signed-loop sum of 573,696.

The program checks signed cancellation for singleton columns, their guards and residual support, shifted seams, matched joins and a filter identity. It checks the correction marginals for four real noncommuting pairs, a complex pair and a zero-mass case. For the complex pair it also verifies that using $D$ in place of $D^{\mathsf T}$ gives the wrong copy marginal.

The program separately tests the bulk energy from $F'(0)$ by numerical quadrature at $u=-1,0,-1/2$. Other floating-point tests cover 672 height columns, elliptic addition and reflection, 144 scale comparisons, the free-line normalization and the periodic kernel. The program checks finite examples. The infinite-volume classification, the analytic estimates and the spectral limits are proved in the paper.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
