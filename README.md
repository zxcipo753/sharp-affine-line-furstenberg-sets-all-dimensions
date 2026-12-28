# Sharp affine-line Furstenberg bounds in all dimensions

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)  
[First deposit, December 27, 2026](https://doi.org/10.5281/zenodo.25681200)

## The dimension bound

Let $E\subset\mathbb R^n$ meet every line of a family of Hausdorff dimension at least $t$ in a set of Hausdorff dimension at least $s$. For $n\ge2$, $0<s\le1$ and $0<t\le2(n-1)$, write $t=2j+u$ with $j$ an integer and $0<u\le2$. Then

$$
\dim_H E\ge j+\min\{s+u,(3s+u)/2,s+1\}.
$$

Compact examples attain equality. The family is measured in the affine Grassmannian, so parallel lines with different offsets count separately. No measurability assumption is needed. In four dimensions, $s=1/2$ and $t=3$ give $9/4$. Two samples alone give $2$.

## Consequences and proof

- Sections 2–4 prove the one-row information bound and a projection estimate for unnormalized measures. The exceptional mass in (5) is proportional to the mass of each restriction. A single projection works at every depth inside every retained fiber.
- Sections 5–6 induct on the number of rows. In a thin rectangle, one evaluation recovers the long coordinates outside a short interval of times. The entropy of the recovered cells cancels the normalization cost in (12).
- Sections 7–8 pass to arbitrary sets and give compact extremizers. For Borel $A\subset\mathbb R^{n-1}\times\mathbb R^{n-1}$ with $\dim_H A\ge t$, put $P_x(a,b)=a+xb$ and $d(t)=j+\min\{u,1\}$. The exceptional times with $\dim_H P_x A<q$ have dimension at most $\max\{2q-t,0\}$ for $0<q\le d(t)$. One compact set attains the bound at every threshold.
- Section 9 gives a weighted volume estimate for planks with two equal short axes. It also proves equivalence of (V) and (T) for a fixed density power. The proof gives a power depending on the loss. It does not establish the cubic endpoint.
- Section 10 needs only the planar incidence estimate when $\min\{t,2(n-1)-t\}\le1$. Even $t$ follows by interpolation from two independent samples.

The incidence inputs are [Ren and Wang, Theorem 4.1](https://arxiv.org/html/2308.08819v3#S4) and [Wang and Zahl, Corollary 1.10](https://arxiv.org/html/2502.17655v1#S1). The proof of (6) uses the latter alone. [Lai, Pang, Sethi and Wang, Theorem 17.3](https://arxiv.org/html/2610.10603v1#S17) treats planks with possibly unequal short axes and is cited for comparison.

The companion paper [Sharp Furstenberg bounds for affine flats in all dimensions](https://doi.org/10.5281/zenodo.25685191) includes the line case. Its Sections 4–5 give a different proof of the information inequality (3) using two resolutions. The argument here uses one projection of all rows, leading also to the weighted plank estimates.

## Finite checks

Run the following commands from this directory with Tectonic and Python 3. The offline build assumes that the TeX resources are cached. For an initial build with an empty cache, run `tectonic main.tex`.

~~~sh
tectonic --only-cached main.tex
python3 -I -B verify.py
~~~

The script uses the standard library, fixed seeds and assertions. It checks exponent identities, scale selection, rectangle intersections, probe inversion, weighted sections, conditional probabilities, entropy inequalities, finite covering trees, rational grids and the stopping rule in Proposition 7. It tests the trimming and information inequalities behind (L) on all nonempty selections from a weighted three-by-three product. The information calculations and exponential tail check use floating point.

A successful run ends with `PASS: finite checks only.` and a scope reminder. The program checks the first two comparisons in (16) on examples. The application of (12), the uniform bounds (3), (6) and (L), the Hausdorff dimension results, and the equivalence of (V) and (T) are proved analytically. No numerical check is used as a proof.

## Formalization

The companion Lean 4 archive (`furstenberg-lean4-v110.tar.gz`) proves the graph-chart endpoint (`Furstenberg.outerEndpoint`) for a line family of positive outer parameter volume, along with selected slicing, counting, and tube estimates. The general dimension-only bound, uniform projection estimate, information induction, general sharpness construction, and plank estimate remain outside Lean 4. See `SCOPE.md` inside the archive for the theorem map and `README.md` for replay instructions.
