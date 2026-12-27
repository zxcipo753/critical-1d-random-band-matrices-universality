Archive: https://doi.org/10.5281/zenodo.25680915 (Concept DOI: https://doi.org/10.5281/zenodo.25680914)

# Universality of eigenvalues and eigenvector profiles for critical one-dimensional random band matrices

**Peiwei Wu** and **Qian Peng**  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 27, 2026

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

## Results

Each unfolded eigenvalue carries the probability measure on the circle assigning mass $|v(x)|^2$ to position $x/N$. The paper studies their joint limit at a bulk energy $E$ when $N/W^2$ tends to a finite positive number $\tau$. The two symmetry classes are real symmetric and complex Hermitian with vanishing off-diagonal second moments $\mathbb E H_{xy}^2$.

* **Theorem 1** treats finite-range convolution profiles with a uniform positive core and bounded scaled variation, including the hard cutoff. It also treats rings of nearest-neighbour blocks. In each class, a Gaussian block ring with bond parameter $b_0$ and block count to block size ratio tending to $b_0\tau/b_f$ gives the same limit. Here $b_f$ is the limiting positive-displacement second moment in bandwidth units for a convolution profile, and the bond parameter for a block ring.
* **Theorem 2** gives tightness and comparison with the Gaussian ensemble having the same variance profile for spatially varying arrays. A general sequence of such arrays may have different subsequential limits.
* **Theorem 3** identifies the time change for locally frozen profiles. At position $x$ the transmission time per unit length is $\tau/(4s^2 b(x))$, where $s=\sqrt{4-E^2}/2$. The spatial coordinates of the marks are unchanged.

For the uniform band on $[-W,W]$, the positive-displacement second moment in bandwidth units is $(W+1)/(6W)$. Thus $b_f=1/6$, and a Gaussian block ring with $b_0=1/4$ has matching ratio $3\tau/2$. The real comparator is itself a critical band model.

## Reading the proof

Sections 2–6 derive the layer estimates and compute the transmission rate from a harmonic flux. Sections 7–8 construct the entrance law and the joint law of Gaussian probes. Section 9 treats the boundary resolvent, including the finite Gaussian external-source kernel in Section 9.2. Sections 10–11 restore the circle and recover the marks from derivatives at simple zeros. Section 12 treats spatial variation.

The comparison with Ghosal and Remy appears in the remark after Theorem 1. The intrinsic argument uses spectral inclusion in Section 3.1, real fixed-energy universality and the classical Gaussian bulk limit in Section 9.2, and Gaussian block count bounds in Sections 11–12. Section 8.2 gives the finite DMPK normalization and a direct chamber argument.

## Reproduction

From this directory, run the following commands with Python 3.8 or later and Tectonic with its TeX resources already cached.

```sh
python3 -I -B verify.py
tectonic --only-cached main.tex
```

The program uses only the Python standard library. It exits with a nonzero status if an identity fails.

| Computation | Scope |
| --- | --- |
| Entry moments and cumulants | Four-step walks at widths 1–4, a mixed third moment, orientations through order 14 and direct matrix-unit chains through order 7 |
| Layer and closure algebra | Ward identities, covariance contractions, a common nonconstant lead, a real closure with a nonunitary endpoint product |
| Transport | Four convolution examples including support zeros, a nonconstant stationary solution and three changing cells with distinct incoming and outgoing weights |
| Transmission | Both generators in ranks 1–3 through power 4, entrance recurrence through power 24 and finite DMPK scaling at one rational configuration |
| External source | Gaussian polynomial duality and Lagrange residues for distinct rational sources of sizes 1–7 |
| Exponents | Selected algebraic identities and inequalities, including the two height endpoints for cumulant orders 3–32 |

These finite tests can detect errors in the formulas. The probability estimates, limiting arguments and cited theorems require mathematical proofs.

The prospective repository address is [zxcipo753/critical-1d-random-band-matrices-universality](https://github.com/zxcipo753/critical-1d-random-band-matrices-universality).
