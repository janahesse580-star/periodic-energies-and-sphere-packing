# Periodic interaction energies, hypersingular pressure and sphere packing

**janahesse580 · v1.0.0 · 2026-12-27 · Research preprint collection · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/periodic-energies-and-sphere-packing/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25694459](https://doi.org/10.5281/zenodo.25694459)

Four preprints investigate how soft interactions encode hard separation and geometric structure. The first optimizes a ratio of a power mean squared to a displacement quadratic form on the torus. The second and third use a pressure that omits the zero self-interaction. The fourth applies a geometric comparison to arbitrary configurations, including the high-power transitions of the third. Each paper specifies its own parameters. In particular, the power-mean exponent of the first paper and the relative Riesz power of the others have different ranges.

* [Power means of periodic interaction kernels and a uniform comparison with hard exclusion](paper/power.pdf)
* [Layer constructions for hypersingular energies and sphere packings](paper/layers.pdf)
* [Reversible walks and entropy at near-optimal periodic configurations](paper/walks.pdf)
* [Voronoi radial moments, hypersingular energies and Gaussian decoding](paper/voronoi.pdf)

## Papers

### Power means of periodic interaction kernels and a uniform comparison with hard exclusion

**[Read the paper](paper/power.pdf)** (22 pages) · [LaTeX](paper/power.tex) · [Literature comparison](docs/power-comparison.md)

#### Results

In **Theorem 1.1**, $p$ ranges over $(0,1)$, $k=(1-p)/p$ and the displacement density is obtained by normalizing any measurable $U$ satisfying

$$
\mathbf 1_{\lbrace |u|\le1\rbrace}\le U(u)\le\min(1,|u|^{-n(2+1/k)}).
$$

Optimize the squared $p$-mean divided by a translation quadratic form over all nonnegative integrable functions on all cubic tori of side greater than four. The logarithm of this optimum per dimension differs from the value for the unit-ball average by $o(1)$ uniformly in both $p$ and $U$. Corollary 1.2 recovers the logarithm of $2^n\Delta_n$ per dimension up to $o(1)$ for any $k_n\to0$ under these hypotheses. Neither the optimal threshold nor a summable error rate is claimed.

* **Lemma 5.2 and Proposition 5.3** use labelled extremizers, a common height at both endpoints and changing the origin of a displacement. The smooth estimates are for fixed auxiliary parameters. The proof of uniformity first removes the smoothing, then treats the ends of the power interval separately.
* **Theorems 8.1 and 9.1** give an angular cost and its integrated form in a fixed number of equal blocks. **Proposition 10.1** shows that the particular integrated bound is covered by the constant trial for two and three blocks. This last test uses a spherical kernel of Zubrilina and a separate shell multiplier estimate.
* **Example A.1** gives two reversible transitions that satisfy the listed algebraic and operator constraints. The displacements have no common Euclidean realization by the states.

#### Checks

[check_variations.py](code/check_variations.py) uses rational series for 216 affine or logarithmic perturbations, 202 row substitutions and 30 slope tests. [check_envelope.py](code/check_envelope.py) verifies two exponential gaps by rational Taylor bounds, the coordinate substitution on 100 inputs, 34,416 subset identities and bounds used for the two colours. Both use the standard library. These finite checks complement the proofs of the limiting statements.

### Layer constructions for hypersingular energies and sphere packings

**[Read the paper](paper/layers.pdf)** (19 pages) · [LaTeX](paper/layers.tex) · [Literature comparison](docs/layers-comparison.md)

#### Results

Use minimum distance one and let $D_d=2^d\Delta_d$ for arbitrary congruent ball packings. In the pressure $Z_d(p)$ each point earns one and each unordered pair pays its inverse-power cost, with exponent $dp>d$. Normalize the result per volume by the unit ball volume. The hard endpoint is $Z_d(\infty)=D_d$.

* **Theorems 3.1 and 3.3** retain a capped section before estimating the interaction between layers in the transverse coordinates. The finite-dimensional comparison is strict over the pure-power majorant in the interior. At the hard endpoint this remains strict after separate optimization of the transverse power for $n\ge3$, $m\ge1$.
* **Theorem 4.1 and Corollary 4.2** compare with the coverage guarantee $D_{n+m} I_{D_n^{-2/n}}(n/2,1+m/2)\ge1$. The ratio of a tangency bound to this guarantee tends to $D_m$ at fixed $m$. These are comparisons between stated lower bounds. They do not assert new density records.
* **Theorems 5.1 and 5.2** separate a weighted diagonal-inclusive energy and an unweighted profit for the transverse section. **Proposition 5.3** identifies an accumulated loss if this formula is used one dimension at a time and the normalized logarithm has a positive limit along the input sequence.
* **Theorem 6.1** bounds the gain from variable column intensities across an arbitrary ordered tree in the independent average. **Theorem 7.1** reduces the best expected intensity with blocking by all earlier proposals to one repeated pattern within a factor $\exp(O(\sqrt n))$. **Corollary 8.1** uses an additional radial kernel estimate. Blocking only by accepted proposals changes the law, as shown by Example 8.2.

#### Checks

[check_sections.py](code/check_sections.py) brackets 792 section optima and checks 144 boundary cases, 660 beta identities and 16 stationary points by rational arithmetic. [hardening.py](code/hardening.py) checks sampling on all subsets for 48 weight vectors, 648 dilation tests and 72 optimized ratios. [tree.py](code/tree.py) uses SymPy and 3,120 finite weight moment tests. [prefix.py](code/prefix.py) examines all 720 priority orders on a six-label example by exact phase intervals. These tests do not determine unknown optimal densities.

### Reversible walks and entropy at near-optimal periodic configurations

**[Read the paper](paper/walks.pdf)** (15 pages) · [LaTeX](paper/walks.tex) · [Literature comparison](docs/walks-comparison.md)

#### Results

Write $\gamma_n=\log(2^n\Delta_n)/n$. For $P>1$ write $G_n(P)$ for the log per dimension of the optimal periodic pressure in (1.2) and (2.3), using energy of degree $-nP$.

* **Theorem 1.1 and Corollary 1.2** represent $\gamma_n$ by weighted conditional step entropies per dimension within $O((\log n/n)^{1/3})$. A second formula represents $P(\gamma_n-G_n(P))$ within $O((\log N/N)^{1/3})$ when $2\le P=o(n)$ and $N=n/P$. The powers, weights and scalar targets are fixed before choosing large-period pressure maximizers and retaining any polynomial fraction of their labels. The kernel is selected anew for each subset. It is reversible and simultaneously controls row entropy, the local inverse-square drift, a lower matrix comparison and global directional isotropy.
* **Theorem 1.3 and Proposition 7.1** control path averages and lifted second moments. The chain with adjusted probabilities has a weighted information formula. Its ordinary entropy has its own formula (7.3). The small trace norm error is absolute. No implication for endpoint entropy or regularity across dimensions is claimed.
* **Proposition 8.1** imposes an inequality on the distance of every ranked neighbor. A variational penalty for violating any of those inequalities estimates the rescaled difference even when $\log p=o(n)$ and $p\ge2$.

#### Checks

[check_walk.py](code/check_walk.py) uses rational arithmetic and SymPy. A recursion conditioning on the first marked transition checks 80 small models at nine path lengths against the lag identity and matrix bounds. It also checks the two orientations in the dual payoff, the first variation with a singular covariance and the cell slopes of six finite envelopes. The finite tests do not certify the high-dimensional estimates.

### Voronoi radial moments, hypersingular energies and Gaussian decoding

**[Read the paper](paper/voronoi.pdf)** (16 pages) · [LaTeX](paper/voronoi.tex) · [Literature comparison](docs/voronoi-comparison.md)

#### Results

The configuration can be any finite set in Euclidean space or all lifts of a periodic set. No constant depends on the number of points or on the period.

* **Theorem 1.1** compares ordered Riesz energy $E_s$ at $s=np>n$ with the normalized negative radial moment $F_s$ of the Voronoi cells. The ratio is in $[(p-1)/(p+1),1]$ whenever edges exist. Its deficit from one is exponentially small in $s$ uniformly over $p\ge p_0>1$. Proposition 5.1 controls the marked integral on layers with at least three points. It counts preimages by pairs active in the image layer.
* **Theorem 1.2** gives endpoint recovery for a noisy midpoint when edges are sampled in proportion to inverse powers. The noise standard deviation is half the edge length divided by $\sqrt{s}$. A positive moment of the rank of the farther endpoint controls entropy even with infinitely many possible endpoints. With unbiased noise a fair orientation bit remains. A small bias recovers the order as well. The dominated extension in Section 9.2 applies to the large-parameter regime of the companion reversible-walk paper.
* **Theorem 1.3** bounds the full sum of Gaussian pairwise error probabilities by $2n+4$ times the nearest-point error at minimum distance at least $2\sigma\sqrt{n}$. At squared distance at least $4(1+\zeta)n\sigma^2$ for fixed $\zeta>0$, the relative gap is exponentially small in $n$. The finite model has equal priors. The periodic decoder must identify the correct lift, counting every other image as a competitor.
* **Corollary 9.1** compares two pressures in the same dimension. It does not imply regularity across dimensions.

#### Checks

[check_layers.py](code/check_layers.py) uses SymPy to certify 16 rational inequalities after substitution to the positive half-line, checks the marked transformation by expansion, and tests 984 collinear cases with fractions. At 55 decimal digits of working precision, mpmath independently evaluates the Gaussian comparison on regular simplices and the moment comparison on cross-polytopes. The numerical tests do not establish any infinite-family inequality.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Periodic interaction energies, hypersingular pressure and sphere packing*. Version 1.0.0. Zenodo. [10.5281/zenodo.25694459](https://doi.org/10.5281/zenodo.25694459). For a specific paper, give its title and page or theorem number as well.
