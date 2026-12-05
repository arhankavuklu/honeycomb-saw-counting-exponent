# The counting exponent for self-avoiding walks on the honeycomb lattice

[Read the paper (PDF)](paper/honeycomb-counting-exponent.pdf) · [LaTeX source](paper/honeycomb-counting-exponent.tex) · [Rebuild the figures and paper](#rebuild-the-figures-and-paper)

![A single honeycomb walk changes color at two cuts, revealing a lower end, a bridge and an upper end.](paper/figures/walk-portrait.png)

The cover shows a 235-edge self-avoiding walk. Its two outermost singly crossed cuts identify the three pieces even after the colors are erased. The command below checks this directly.

```sh
python -m checks portrait-walk
```

For walks starting at one vertex of the regular honeycomb lattice, the anonymous manuscript derives $c_n=\mu^n n^{11/32+o(1)}$ at every length, with $\mu=\sqrt{2+\sqrt2}$. Summing over length gives susceptibility exponent $43/32$. The derivation uses transfer, polygon, full-box and renewal results from four September 2026 preprints. The manuscript’s appendix records the imported results, their hypotheses and exact source locations. The four preprints are pinned to [this source revision](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints). This repository supplies finite graph counts, independent evaluations of the formulas and the source of the illustrations.

## Install and run

From the repository root, create an environment with **CPython 3.12.14**. The reference installer is pip 25.0.1. The direct and transitive Python dependencies have exact versions in [requirements.txt](requirements.txt).

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install pip==25.0.1
python -m pip install -r requirements.txt
python -m checks --list
python -m checks all
```

The final line of the full suite is `29 checks passed.` Each check can also run in a fresh process with the command shown below. The runner uses one BLAS thread. A failed check raises an assertion and exits with a nonzero status. The reference outputs were captured from the 29 individual commands in the pinned environment. Numerical comparisons use the precision stated beside each check. Printed decimals are rounded.

| Where to start | What it exercises | Checks |
| --- | --- | ---: |
| [Walks on the graph](#walks-on-the-graph) | The cover, joining, projection, finite slabs | 8 |
| [Spin rows and link patterns](#spin-rows-and-link-patterns) | Local matrices, exchange, fusion, basis changes | 6 |
| [Real roots and scalar residues](#real-roots-and-scalar-residues) | Root equations, numerical integration and determinants | 9 |
| [Physical projection and renewal](#physical-projection-and-renewal) | Magnetic current, two initial half-edges and return laws | 6 |

In the tables, $a$ and $r$ denote absolute and relative tolerances in componentwise comparisons. “Relative norm” uses the Euclidean norm on vectors and its flattened equivalent on matrices, with a denominator floor of $10^{-13}$. Exact checks compare integer counts, paths or finite-field elements. Here $N$ counts the number of ports around a cylinder and $H$ counts rows of height. Each code block below shows the command at the shell prompt followed by its expected output.

## Walks on the graph

| Check | Assertion | Precision |
| --- | --- | --- |
| `portrait-walk` | Recover the cover walk’s two ends and bridge from its extreme singly crossed cuts. Check every edge and distinct vertex in integer coordinates. | Exact |
| `split-counts` | Count disjoint ordered pairs of arms of lengths $i,j$ and compare with direct enumeration of walks of length $i+j$. | Exact |
| `polygon-arms` | Count pairs of arms forming a polygon and compare with independent counts of oriented rooted polygons, including the multiplicity of the second marked vertex. | Exact |
| `end-sewing` | Compare a convolution of two ends and a bridge with direct counts of walks having the required extreme crossings. | Exact |
| `bridge-renewal` | Factor bridges at their first interior singly crossed cut. Retain every integer coefficient by vertex length and terminal displacement. | Exact |
| `cap-renewal` | Factor paths from each vertex color into a cap and a bridge at the first singly crossed cut above the source. | Exact |
| `cap-lifts` | Lift cylindrical caps to planar ends, reverse the construction, and count by length, source color and final port. Exclude collisions after projection. | Exact |
| `slab-sources` | Compare the two initial half-edge masses from graph search with the spin row on twelve finite slabs. | $a=10^{-12},~r=10^{-11}$ |

**Commands and expected output**

```console
$ python -m checks portrait-walk
portrait-walk: 235 edges; singleton cuts [0, 1, 10]; recovered vertices 63 + 94 + 79

$ python -m checks split-counts
split-counts: 12 exact splits; c_8=336, c_16=56268

$ python -m checks polygon-arms
polygon-arms: perimeters 3..12; at 12, 24 oriented rooted polygons, 264 marked pairs

$ python -m checks end-sewing
end-sewing: exact at 1..15 vertices; 10864 sewable translation classes at 15

$ python -m checks bridge-renewal
bridge-renewal: 9 cylinders, integer length/port coefficients; width 3, height 4: 2448 bridges

$ python -m checks cap-renewal
cap-renewal: 28 source/slab cases; both colors, lower depths 0, 1, 2; exact coefficients

$ python -m checks cap-lifts
cap-lifts: 12 source/slab cases through 14 vertices; 434 colliding projections excluded

$ python -m checks slab-sources
slab-sources: 12 finite slabs, 24 graph/spin masses; atol=1e-12, rtol=1e-11
```

## Spin rows and link patterns

| Check | Assertion | Precision |
| --- | --- | --- |
| `local-inversion` | Check the swap at zero and invert the local operator at four regular real or complex arguments. | Relative norm $2\times10^{-12}$ |
| `local-fusion` | Check two rank reductions against explicit cup insertions and verify their action on a third site. | Relative norm $2\times10^{-12}$, rank cutoff $10^{-11}$ |
| `yang-baxter` | Multiply the two orders of three local operators on all 27 spin words. | Relative norm $2\times10^{-12}$ |
| `row-commutation` | Test commutation at four unequal sites and check the separately implemented adjoint at three twists in each of three charge sectors. | Relative norm $2\times10^{-12}$ |
| `link-transfer` | Enumerate every row-edge subset, verify strong connectivity and a self-loop, construct both charge embeddings, and compare the full geometric and spin transfers. | Relative norm $3\times10^{-12}$, rank cutoff $10^{-11}$ |
| `dense-determinant` | Compare the occupied-site link determinant with its trigonometric product and test the predicted null direction at $\lambda=\pi/3$. | Log-modulus $a=3\times10^{-10}$, smallest/largest singular value $\le2\times10^{-12}$ at the singular angle |

**Commands and expected output**

```console
$ python -m checks local-inversion
R(0) is the swap; R12(u) R21(-u) is the identity at 4 arguments.

$ python -m checks local-fusion
2l: rank 3; 3l: rank 1. Both factorizations and 6 third-site fusions agree.

$ python -m checks yang-baxter
The two 27x27 Yang-Baxter products agree at 3 spectral pairs.

$ python -m checks row-commutation
9 inhomogeneous width-4 sectors/twists: full row products and adjoints agree.

$ python -m checks link-transfer
N=3  link dimension=6  primitive row; both charge sectors intertwine
N=4  link dimension=16  primitive row; both charge sectors intertwine
N=5  link dimension=45  primitive row; both charge sectors intertwine

$ python -m checks dense-determinant
k=1  dimension=1  three determinant products agree
k=3  dimension=3  three determinant products agree
k=5  dimension=10  three determinant products agree
k=7  dimension=35  three determinant products agree
k=9  dimension=126  three determinant products agree
k=3,5,7,9  critical matrices singular at lambda=pi/3
```

## Real roots and scalar residues

| Check | Assertion | Precision |
| --- | --- | --- |
| `bethe-jacobian` | Solve both root systems, check order and positive Gaudin determinants, reflect the magnetic list and differentiate each equation by a complex step. | Root residual and reflection $a=2\times10^{-11}$, derivative $a=2\times10^{-12},~r=2\times10^{-11}$ |
| `twist-escape` | Track the largest neutral root over 18 twists per width. Integrate its last equation independently, differentiate all equations at a middle twist, and compare the retained roots with the separately solved magnetic roots. | Root residual $a=3\times10^{-12}$, tail identity $a=7\times10^{-14}$ and $r=2\times10^{-9}$, twist derivative $a=2\times10^{-8}$ and $r=2\times10^{-6}$, retained roots $a=6\times10^{-7}$, final scaled root $r=6\times10^{-6}$ |
| `density-transform` | Integrate the real-root density and compare its Fourier transform, distribution function and scattering equation with the stated expressions. | $a=3\times10^{-12}$ |
| `root-quantiles` | Check the magnetic quantile displacement and its antisymmetry up to width 127. | Displacement $<0.21$, reflection $a=4\times10^{-11}$ |
| `root-products` | Compare the continuum harmonic recurrence and the normalized finite cosine products with products over reflected root pairs. | Continuum $a=3\times10^{-12}$, finite $a=8\times10^{-11}$ |
| `residue-force` | Integrate the logarithmically singular pair potential against the root density and compare with the site potential at seven offsets. | $a=2\times10^{-11}$ |
| `residue-decomposition` | Reassemble the logarithm of the residue ratio from root deletion, displacement, determinant and normalization terms. | $a=8\times10^{-10}$ |
| `jacobian-traces` | Compare the log determinant from a trace series with a Cholesky calculation for both lists at four widths. | Series tail $<10^{-11}$, $a=3\times10^{-11}$ |
| `remote-pair` | Solve the remote quadratic in the prime field, check both full equations, exclude singular root ratios and reconstruct the entire Jacobian. | Exact in $\mathbb F_{41}$ |

**Commands and expected output**

```console
$ python -m checks bethe-jacobian
12 root systems at N=3,4,9,16,33,64: ordered roots, positive determinants,
magnetic reflection and all complex-step Jacobian columns agree.

$ python -m checks twist-escape
N=5: 18 twists; at gap 2^-20, Y=6.74826, finite-root error=4.37e-07
N=7: 18 twists; at gap 2^-20, Y=6.87305, finite-root error=4.44e-07
N=9: 18 twists; at gap 2^-20, Y=6.96667, finite-root error=4.48e-07

$ python -m checks density-transform
8 Fourier modes, 7 CDF values and 7 real-space convolution values agree (abs tol 3e-12).

$ python -m checks root-quantiles
N=7,15,31,63,127: largest |N F(y_j)-j| = 0.011800 (bound 0.21).

$ python -m checks root-products
3 harmonic identities and 20 finite cosine products agree (abs tol 3e-12 and 8e-11).

$ python -m checks residue-force
The convolution g*rho=L_1 holds at 7 offsets by singular quadrature (abs tol 2e-11).

$ python -m checks residue-decomposition
Deletion + motion + determinant + log(2*pi) reconstruct log d_N at 5 widths (abs tol 8e-10).

$ python -m checks jacobian-traces
8 quantile determinants agree by trace series and Cholesky (abs tol 3e-11; series tails <1e-11).

$ python -m checks remote-pair
F_41: roots=(16,37), Jacobian=[[4,13],[33,25]], determinant=40.
```

## Physical projection and renewal

| Check | Assertion | Precision |
| --- | --- | --- |
| `magnetic-spectrum` | Compare the Perron eigenvalue with the three-term root formula and propagate the same eigenvector at three row arguments. | Relative norm $5\times10^{-9}$ |
| `current-residue` | Compute the normalized complex projected current from left and right eigenvectors and compare its modulus and phase with the ordinary-residue ratio. | Relative norm $5\times10^{-9}$ |
| `ward-identity` | Compare the two cap contractions at heights 0 through 6, then check the rank-one projection and positivity of its seed mass. | Relative norm $5\times10^{-9}$ |
| `tagged-germs` | Recover each positive localized source from the spin row, and compare the sum-to-difference ratio with the two-tag prediction from the roots. | Relative norm $5\times10^{-9}$ |
| `remote-projection` | Solve for the caps on the longer chain and isolate the tagged projection. Check the normalized coefficient first as the separation $B$ increases at each detuning, then as the detuning decreases. | Cap equations $2\times10^{-11}$ relative, $B=13$ references $a=10^{-6}$, last sample within $2\times10^{-4}$ of 1 |
| `renewal-plateau` | Compare singleton returns predicted by the row with direct enumeration, check renewal convolution, the truncated mean and the large-height plateau through $16N$ rows. | $a=6\times10^{-12}$ on renewal identities and enumerated masses |

**Commands and expected output**

```console
$ python -m checks magnetic-spectrum
N=3  rho=0.82973417  3 row arguments agree
N=5  rho=0.89342465  3 row arguments agree
N=7  rho=0.92247534  3 row arguments agree
N=9  rho=0.93909673  3 row arguments agree

$ python -m checks current-residue
N=3  d_N=5.1134515  current/d_N=-0.5000000-0.5000000i
N=5  d_N=6.7170467  current/d_N=-0.5000000-0.5000000i
N=7  d_N=8.0466495  current/d_N=-0.5000000-0.5000000i
N=9  d_N=9.2122867  current/d_N=-0.5000000-0.5000000i

$ python -m checks ward-identity
N=3  |summed current|=2.2965094  H=0..6 and projection agree
N=5  |summed current|=3.2883133  H=0..6 and projection agree
N=7  |summed current|=4.1384109  H=0..6 and projection agree
N=9  |summed current|=4.9021035  H=0..6 and projection agree

$ python -m checks tagged-germs
N=3  up=1.0409750  down=0.5756427  tag ratio=3.4741149
N=5  up=1.1255146  down=0.7981124  tag ratio=5.8754251
N=7  up=1.1985823  down=0.9394627  tag ratio=8.2511912
N=9  up=1.2619722  down=1.0447727  tag ratio=10.6203980

$ python -m checks remote-projection
N=3   normalized full tagged coefficient
delta       B=9       B=11      B=13
0.120   1.008376  1.008361  1.008361
0.060   1.002262  1.002206  1.002204
0.030   1.000789  1.000571  1.000567
0.015   1.001018  1.000160  1.000144

$ python -m checks renewal-plateau
N=3: return mass=1.00000000  truncated mean=1.02838081  Perron plateau=0.97240243
N=5: return mass=1.00000000  truncated mean=1.09813819  Perron plateau=0.91063220
N=7: return mass=1.00000000  truncated mean=1.16278902  Perron plateau=0.86000124
```

## Rebuild the figures and paper

The seven standalone vector figures are included under [paper/figures](paper/figures). The geometry renderer needs pdfLaTeX, TikZ, the `standalone` class and Latin Modern fonts. The data renderer uses the pinned Python environment. The reference TeX toolchain is TeX Live 2025, with pdfTeX 1.40.26 and PGF/TikZ 3.1.10.

From the repository root, these commands regenerate all seven PDFs in place.

```sh
python paper/figures/render_geometry.py
OPENBLAS_NUM_THREADS=1 python paper/figures/data_plots.py
```

| Renderer | Figures |
| --- | --- |
| [Geometric constructions](paper/figures/render_geometry.py) | [One walk, two cuts](paper/figures/walk-portrait.pdf) · [Cylinder and lift](paper/figures/cylinder-lift.pdf) · [Four-bridge decomposition](paper/figures/four-bridges.pdf) |
| [Finite-system plots](paper/figures/data_plots.py) | [Root quantiles](paper/figures/data-root-quantiles.pdf) · [Escape of the last root](paper/figures/data-twist-escape.pdf) · [Residue accounting](paper/figures/data-residue-accounting.pdf) · [Cylinder renewal](paper/figures/data-cylinder-renewal.pdf) |

The cover preview can be regenerated with Poppler 25.03.0.

```sh
pdftocairo -png -singlefile -r 300 -antialias best paper/figures/walk-portrait.pdf paper/figures/walk-portrait
```

The two-source port diagram is drawn directly in the manuscript with TikZ. To compile the paper and its appendix, run `latexmk` from the paper directory. It reruns pdfLaTeX until the cross-references settle.

```sh
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error honeycomb-counting-exponent.tex
```

The distributed PDF uses a fixed build timestamp. To use the same
timestamp, set `SOURCE_DATE_EPOCH=1796428800` and `FORCE_SOURCE_DATE=1`
in the environment when running `latexmk`.
