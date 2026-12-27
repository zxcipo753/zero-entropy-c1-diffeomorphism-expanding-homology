Archive: https://doi.org/10.5281/zenodo.25678783 (Concept DOI: https://doi.org/10.5281/zenodo.25678782)

# A zero-entropy C^1 diffeomorphism with expanding integral homology

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Theorem

On a closed connected oriented smooth 14-manifold, we construct an orientation-preserving diffeomorphism $F$ with $F,F^{-1}\in C^1$. Every invariant probability is supported on fixed points. In an integral basis,

$$
H_2(M;\mathbb Z)\cong\mathbb Z^2,\qquad
F_{*,2}=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
h_{\mathrm{top}}(F)=0,\qquad
\rho(F_*)=\lambda=\frac{3+\sqrt5}{2}.
$$

Here the spectral radius is taken on total real homology. For every positive integer $k$, the entropy of $F^k$ remains zero while the logarithm of its homological spectral radius is $k\log\lambda$. The example rules out every universal positive multiple of $\log\rho$ as a lower bound for entropy in this class. The least possible dimension remains undetermined by this construction.

## Reading the proof

Shub's [suspension example, pp. 37–38](https://doi.org/10.1090/S0002-9904-1974-13344-6) separates entropy from homological growth on a complex. Sections 2–4 thicken the suspended torus and specify nonsingular maps at its poles. Sections 5–7 explain how two registers can act on a single position even when a weak read moves the point to the equator one iterate before a full read. Section 8 constructs the global inverse on the double and proves the invariant-measure assertion. Section 9 determines the integral action in all degrees.

The companion paper [Diffeomorphisms of arbitrary finite smoothness violating Shub's entropy conjecture](https://doi.org/10.5281/zenodo.25678363) gives $h_{\mathrm{top}}=7\log\lambda<8\log\lambda=\log\rho$ for every finite integer regularity $r\ge1$ in dimension $65+8b$ for one fixed $b\ge24$. The present proof uses its two waiting intervals and trapping construction. Using one position eliminates the seven independent moving factors.

The [September 25 paper of OpenAI](https://github.com/openai/math/tree/main/preprints/A-C1-Counterexample-to-the-Entropy-Conjecture-September-25-2026) treats a noninvertible self-map. [Gogolev's December 4 workshop abstract](https://dynsys.s3.us-east-1.amazonaws.com/DW-2026-schedule.pdf#page=2) mentions a possible discussion of an invertible modification in dimension 60. The abstract does not establish what was presented orally. We make no claim of priority.

## Reproducing the computations

Run from this directory with Python 3 and Tectonic.

```sh
python3 -I -B verify.py
tectonic main.tex
```

The verifier runs offline with the Python standard library. It raises an exception on failure and prints a final PASS line on success. Tectonic may need to fetch TeX resources on its first run.

- Integer arithmetic checks the proposed homology blocks, total rank 16, polynomial $(x-1)^8(x^2-3x+1)^4$, and selected traces.
- Exact rational arithmetic checks scalar bounds, 256 series tails, 60 small-gain register examples and 936 triples of phase cells for both signs. A linear ramp stands in for the smooth step in the combinatorial tests.
- Floating-point tests sample the smooth weights at 4,097 phases and illustrate the two delays for eight initial phases. The simulation uses $\eta=2^{-24}$ for illustration. Equation (12) fixes the geometric scale in the proof.

The program takes the topological description as input. The embedding, uniform estimates, convergence with derivatives, inverse, duality and entropy arguments are analytic. There is no formal proof certificate for this theorem.
