# Complete Classification of Locally Stable Ground States and GNS Spectral Gaps for the Two-Sided Spin-Half XYZ Chain

Qian Peng and Peiwei Wu  
First released December 30, 2026 · Revised January 1, 2027 · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/complete-ground-state-classification-spin-half-xyz-chain)

Release v1.2.0 · [Zenodo record for all versions](https://doi.org/10.5281/zenodo.25769058)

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

At zero coupling every state qualifies and there is no positive spectrum. Section 4 defines $s,P,\gamma$ and $d=P-\gamma$. For $d<\gamma$ a bound pair gives the bulk edge. For $d\ge\gamma$ it is the cost of two separated walls, $4sM$. The table uses Pauli units. For example, the easy-axis wall gap at $(4,4,5)$ is $4$, and the free massive line has bulk gap $4(Z_0-X_0)$.

In the first two rows the positive edge belongs to the continuous spectrum. In both gapless rows the full spectrum is $[0,\infty)$.

## Reading the proof

- Sections 2 and 3 recover the [ferromagnetic classification](https://doi.org/10.4310/ATMP.1998.v2.n3.a4) and the [four-sector gap](https://doi.org/10.1023/A:1007351803403).
- Sections 4–10 and Appendix A control the periodic doublet, the twisted one-wall band, the allowed tails, the one-site polarization and the two mechanisms for the bulk edge. Appendix B compares energy conventions.
- Section 11 treats $J_x=J_y=J>0$ and $-1\leq J_z/J<1$, including the known free point. The proof allows arbitrary local competitors, including charged and nonperiodic ones. It gives no rate for finite windows and no tent response bound.
- Theorem 12.1 treats the first two rows on compact parameter sets at $R=1$. For each fixed period and nonincreasing rapid decay envelope $\rho$ with $\rho(0)=1$, sufficiently small interactions preserving spin reversal by $X$ leave exactly two pure locally stable states. The allowed envelopes include exponential, stretched-exponential and finite-range bounds. Both states inherit the period and have a common gap differing from $2sD_*$ by at most $C\epsilon$. Competitors need no periodicity.
- Lemma 12.3 reduces a reversal-invariant local defect with rapidly decaying approximation error to a two-dimensional matrix at the continuum edge. Theorem 12.4 shows that weakening one bond by a small fraction $t>0$ pins interfaces of both orientations. The binding energy is asymptotic to $(m+|\beta|)^2t^2/(4\alpha)$, where $m$ is the minimum one-wall energy and $\alpha$ is the quadratic coefficient of its dispersion. Corollary 12.5 counts the levels below the continuum by the positive eigenvalues of $H_t(0)$ and excludes an eigenvector at the threshold, including when the leading matrix is singular.

For $-1<u=J_z/J<1$, Appendix C proves that the midpoint arrow Gibbs law is unique among periodic laws and that its full tail is trivial. Section 11.3 uses periodic uniqueness for the conditioned rows. Section 11.4 uses tail triviality for purity. The proof adapts arguments of [Peng and Wu](https://doi.org/10.5281/zenodo.25820278) and derives both properties in the paper. The negative four-spin branch uses the [six-vertex circuit result of Glazman and Lammers](https://doi.org/10.1007/s00220-025-05259-9). The endpoint $u=-1$ uses the [square-lattice random-cluster continuity theorem](https://doi.org/10.1007/s00220-016-2759-8).

[Li and Zou, Lemmas XI.9–XI.10](https://arxiv.org/abs/2611.06528) give a quantitative exact-marginal construction. [Section 8.3 of *Periodic gaps, bulk uniqueness and boundary stability in quantum spin chains*](https://github.com/LUOLINGc325/EDGE-Public/blob/e3abadc15d8c68c79dcc1ee24cc76395e9fd575a/papers/spin-one-bulk-uniqueness/paper.md) applies it to two buffers under a uniform periodic gap. Section 11.5 gives an independent vectorization argument and uses [universal recovery for partial trace](https://doi.org/10.1007/s00023-018-0716-0) to handle arbitrary locally stable states without assuming a gap or translation invariance.

## Reproduction

The article is self-contained as a LaTeX source file with an embedded bibliography. Compile `main.tex` with Tectonic. The companion program uses only the Python standard library.

~~~sh
python3 -I -B -W error verify.py
~~~

If the distribution includes `SHA256SUMS.txt`, check the files before rebuilding. A fresh PDF can differ in its build metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

With the local derivatives supplied in units of $b$, the program tests 16 shift-removed insertions for $H_{N,p}+NI$, 64 commutators and eight torus rotations. Other exact checks cover the signed reduction on integer triples in $[-3,3]^3$, both midpoint parities, the kink block and gap factors, the endpoint flux, 4,088 move-orbit labels, 36 vector recurrences, guarded columns, shifted seams and matched joins.

| Torus | Genus zero | Genus one | Signed-loop sum |
| --- | ---: | ---: | ---: |
| $2\times4$ | 191 | 65 | 1,344 |
| $4\times4$ | 45,107 | 20,429 | 573,696 |

Finite examples check 256 weighted end overlaps, integrated polynomial row Gram matrices at widths 2 and 4, the six-vertex sign expansion on four plaquettes, the product-spin tilt, folded minima for periods 1 through 8 and the defect criterion with singular leading matrix. The marginal tests cover four real noncommuting pairs, a complex pair requiring the transpose on the copy, and zero residual mass.

Floating-point tests cover 672 height columns with both period shifts, elliptic addition and reflection, 144 scale comparisons, the Jacobi dispersion and curvature, bulk thresholds, free-line normalization, critical velocities and the torus kernel. Quadrature tests the bulk energy from $F'(0)$ at $u=-1,0,-1/2$. These calculations test finite identities and numerical examples. The paper supplies the analytic estimates and the infinite-volume arguments.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
