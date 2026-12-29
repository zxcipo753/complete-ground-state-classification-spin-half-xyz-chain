# Complete Classification of Locally Stable Ground States and GNS Spectral Gaps for the Two-Sided Spin-Half XYZ Chain

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
December 30, 2026 · [Repository](https://github.com/zxcipo753/complete-ground-state-classification-spin-half-xyz-chain) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff)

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

## Reading the proof

- Sections 2 and 3 recover the [ferromagnetic classification](https://doi.org/10.4310/ATMP.1998.v2.n3.a4) and the [four-sector gap](https://doi.org/10.1023/A:1007351803403).
- Sections 4–10 and Appendix A control the periodic doublet, the twisted one-wall band, the allowed tails, the one-site polarization and the two mechanisms for the bulk edge. Appendix B compares energy conventions.
- Section 11 treats $J_x=J_y=J>0$ and $-1\leq J_z/J<1$, including the known free point. The proof allows arbitrary local competitors, including charged and nonperiodic ones. It gives no rate for finite windows and no tent response bound.
- Section 12 proves stability of the ordered bulk phases and a positive lower bound on their gaps under small symmetric perturbations of fixed range on compact interior sets. It leaves possible perturbed interface states open.

The critical argument uses the positive-weight arrow theorem of [Peng and Wu](https://doi.org/10.5281/zenodo.25766307), the [square-lattice random-cluster continuity theorem](https://doi.org/10.1007/s00220-016-2759-8) at the zero-weight endpoint, and [universal recovery for partial trace](https://doi.org/10.1007/s00023-018-0716-0).

## Reproduction

Run the following commands from the repository root. The program uses only the Python standard library.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

For a copy of the distributed files, run the checksum command before rebuilding. A fresh PDF can differ in its build metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The exact tests cover 16 derivative and shift identities, 64 commutators, eight torus rotations, the kink projectors, the endpoint flux, 4,088 move-orbit labels, and both eliminations on 36 vector recurrences. They also test local column cancellation, matched joins, a filter identity and four noncommuting marginal corrections. The loop test enumerates all turn assignments on the $2\times4$ and $4\times4$ tori. The latter gives genus counts 45,107 and 20,429 and a signed-loop sum of 573,696.

Floating-point tests cover 672 height columns, elliptic addition and reflection, 144 scale comparisons, the free-line normalization, three values of the critical pressure derivative and the periodic kernel. The program checks finite examples. The infinite-volume classification, the analytic estimates and the spectral limits are proved in the paper.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
