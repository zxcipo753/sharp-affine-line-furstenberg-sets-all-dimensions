# Sharp affine-line Furstenberg bounds in all dimensions

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

## Main result

Suppose $E\subset\mathbb R^n$ meets every member of a family of affine lines of Hausdorff dimension at least $t$ in a set of Hausdorff dimension at least $s$. For $n\ge 2$, $0<s\le 1$ and $0<t\le 2(n-1)$, write $t=2j+u$ with $j$ a nonnegative integer and $0\le u\le 2$. The sharp lower bound is

$$
\dim_H E\ge j+\min\{s+u,(3s+u)/2,s+1\}.
$$

Compact sets attain equality. The parameter $t$ measures the family in the affine Grassmannian. Parallel lines with different offsets count separately, and the intersection times may vary from line to line. For example, in four dimensions $s=1/2$ and $t=3$ give $9/4$. Interpolating from two samples alone gives $2$.

## Reading the proof

- Sections 2–4 turn a planar incidence estimate into a mutual information bound for one row and construct a projection that controls the remaining rows in every surviving fiber. The exceptional mass in (5) scales with the mass of each restriction.
- Sections 5–6 induct on the number of rows. Inside a narrow box, one evaluation recovers the long coordinates except on a short interval of times. The normalization cost in (12) cancels in the recovery argument.
- Sections 7–8 pass from finite laws to arbitrary sets and construct compact examples at common scales.
- Section 9 deduces a weighted volume estimate for planks with two equal short axes. Section 10 gives alternative reductions near the endpoints of the parameter range.

The two analytic inputs are [Ren and Wang, Theorem 4.1](https://arxiv.org/pdf/2308.08819v3#page=9) and [Wang and Zahl, Corollary 1.10](https://arxiv.org/pdf/2502.17655v1#page=8). The projection estimate uses the latter alone. [Lai, Pang, Sethi and Wang, Theorem 17.3](https://arxiv.org/pdf/2610.10603#page=148) is cited for comparison in Section 9. The proof uses no higher-dimensional plank theorem.

## Reproducing the checks

Run these commands from the directory containing the manuscript. The offline build requires Tectonic with the necessary TeX resources already cached.

~~~sh
tectonic --only-cached main.tex
python3 -I -B verify.py
~~~

The Python program uses only the standard library, with fixed seeds and assertions enabled. It tests exponent identities, scale selection, rectangle intersections, inversion of probe matrices, weighted sections, conditional probabilities, entropy inequalities, covering trees and rational-grid examples. It uses integer or rational arithmetic except for information calculations and an exponential tail check.

A successful run ends with `PASS: finite checks only.` followed by a scope reminder. In particular, the program tests both data-processing comparisons in (16) on finite laws. Applying (12) in its final line, proving the uniform exceptional-mass estimate (6) and passing to Hausdorff dimension all require the analytic arguments in the paper.
