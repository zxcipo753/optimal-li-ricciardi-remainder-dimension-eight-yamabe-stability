# Compactness for the optimal Li–Ricciardi remainder and asymptotics for Yamabe stability

Peiwei Wu and Qian Peng  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 30, 2026

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Arithmetic checks](verify.py) · [Repository](https://github.com/zxcipo753/optimal-li-ricciardi-remainder-dimension-eight-yamabe-stability)

## The best remainder coefficient

Let $M$ be a smooth closed connected manifold of dimension $n\ge 3$ with $0<Y<S$, where $Y$ is its Yamabe constant and $S$ is the round sphere constant in the same energy units. Set $p=2n/(n-2)$ and $q=2n/(n+2)$. For the conformal Laplacian $L_g$ and a smooth positive weight $f$, the paper studies the least $C_f$ in

$$
S\|u\|_p^2\le \langle L_g u,u\rangle+C_f\|fu\|_q^2.
$$

The weighted problem is the unweighted one for the metric $fg$. Every maximizing sequence normalized in $L^p$ is precompact in $H^1$ through dimension eight, and in all dimensions for locally conformally flat metrics. From dimension nine on, every class under consideration with $W_g\not\equiv0$ admits a representative with nonattainment and concentration at any prescribed point of nonzero Weyl curvature.

Theorem 1 gives a variational test for the existence of a compact representative in these latter classes. In each class passing that test one can also obtain equality at the concentration level either with or without an extremal. The paper leaves open whether every such class passes the test. The dimension threshold concerns the optimal remainder and its minimizers. The lower-order term in equation (3) is essential.

## Reading guide

| Results | Where to look |
| --- | --- |
| Compactness, the cutoff balance and prescribed concentration | Theorems 1–2, Sections 2–5 and the low-dimensional argument in Section 8 |
| Sharp Weyl coefficient, lower exponent and six-dimensional Lorentz estimate | Theorem 3, Sections 4, 6 and 7 |
| Optimal Green correction near concentration and strict gain | Theorem 5, equations (21)–(27) |
| Projection onto the Yamabe minimizers and the exponent transition | Theorem 6, Section 9 |
| Asymptotic constants and the limiting profile at the outer radius | Theorem 7, equations (32)–(42) |

For $n\ge6$ with $W_g\not\equiv0$, let $c_\gamma$ be the optimal stability constant in (28) and $b_0=1-Y/S$. For $n\ge7$ the gap $b_0-c_\gamma$ is asymptotic to a positive constant times $\gamma^{-4(n-2)/((n+2)(n-6))}$. At six, (34) determines the limit of $\log(1/(b_0-c_\gamma))/\sqrt{\gamma}$. The multiplicative prefactor of the gap at six remains undetermined.

The [2002 announcement](https://doi.org/10.1016/S1631-073X%2802%2902529-3) and [full article by Li and Ricciardi](https://doi.org/10.3934/cpaa.2003.2.1) give the background to the remainder problem. The stability quotient is due to [Andrade, König, Ratzkin and Wei](https://arxiv.org/abs/2608.10324). Section 9.3 converts between the two Green function conventions. The proofs derive the mass correction and asymptotic constants independently and use no results from unrefereed preprints.

## Reproduction

Run these commands in the directory containing the paper. The script requires Python 3.8 or newer and only the standard library. The bibliography is included in the LaTeX source.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
tectonic main.tex
~~~

The checksum manifest covers the distributed source, PDF, script, this guide and the citation file. The PDF was built with Tectonic 0.17.0. A different typesetter, font set or TeX bundle can change the PDF bytes.

The script checks rational identities and polynomial signs, low-dimensional values, the algebra of the radial moment recurrence, the two scale laws and the exterior profile. It checks the example Weyl tensor in dimensions 9 and 12, with some contractions evaluated at two vectors per dimension. The general tensor calculations, elliptic estimates and compactness proofs are analytic. Running the script does not certify them.

## Citation and license

The author order and release metadata are in [CITATION.cff](CITATION.cff). The work is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
