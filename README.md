# The counting exponent for self-avoiding walks on the honeycomb lattice

**Arhan Kavuklu** · Research preprint for independent review

[Read the paper (PDF)](paper/honeycomb-counting-exponent.pdf) · [How this proof came about](docs/how-the-proof-came-about.md) · [Run the checks](#install-and-run) · [LaTeX source](paper/honeycomb-counting-exponent.tex)

How many $n$-step walks can start at one honeycomb vertex without visiting any vertex twice? The exponential growth rate is known exactly. This paper proposes that the remaining factor has power **$11/32$**, giving the susceptibility exponent **$43/32$**. The argument depends on specific results from four OpenAI preprints. Appendix A identifies each input and its hypotheses. The 33 reproducible checks in this repository test finite cases of the argument. [Four preprints at the revision used in the paper](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints)

![A 235-edge walk on the honeycomb lattice beside a 6,000-step pivot sample. In each walk, two dashed lines separate the rust ends from a teal bridge.](paper/figures/walk-portrait.png)

**Two cuts at two scales.** Cover up the colours. The lowest and highest rows crossed exactly once still pick out the bridge. The grey box at the start of the long walk shows the footprint of the short walk at the same scale. The sample was chosen so all three pieces are visible. [Vector figure](paper/figures/walk-portrait.pdf) · [Check both decompositions](#walks-on-the-graph)

## AI use

Arhan’s account begins with a question he had while reading a preprint about the **diameter** of a typical walk. Could those same tools say how many walks there are? He describes his work with GPT-6.2 Astra, his discussions with Claude and Gemini, the point where the argument stalled, and the estimates he would most like experts to examine. [Read *How this proof came about*](docs/how-the-proof-came-about.md)

## From one starting point to the count

The quantity accessible on a cylinder sums a current over the whole rim. Counting walks requires a positive weight for walks starting at one specified midpoint. The proposed proof introduces a variable at a marked site. Two evaluations built from the same polynomial connect the summed current to that local weight, at a cost of $N^{-3/8+o(1)}$ for circumference $N$. [The breakthrough in Arhan’s words](docs/how-the-proof-came-about.md#the-breakthrough)

![Phase and constant-modulus curves of the tagged amplitude at width 13, beside cylinder diagrams showing the summed rim current and the two possible first steps from one midpoint.](paper/figures/tagged-source.png)

*At circumference 13, the white dots show the zeros fixed by the Bethe roots. The arrow indicates the global reading. The diamonds are the real parameter shifts used in the calculation. [Vector figure](paper/figures/tagged-source.pdf)*

![Proof roadmap tracking the summed current through localization and the passage to the plane, then showing where sewing and the four-bridge cover give matching counting powers.](paper/figures/proof-roadmap.png)

Each planar end contributes the power $25/64$. Sewing two ends to a bridge of prescribed length gives the lower-bound power $2(25/64)-7/16=11/32$. A four-bridge cover gives the matching upper bound. The resulting claim is $c_n=\mu^n n^{11/32+o(1)}$ for $\mu=\sqrt{2+\sqrt{2}}$. The roadmap links each step to the relevant statement in the paper. [Vector roadmap](paper/figures/proof-roadmap.pdf) · [Paper, Figure 2 and Table 1](paper/honeycomb-counting-exponent.pdf#page=3)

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

The final line of the full suite is `33 checks passed.` Each check can also run in a fresh process with the command shown below. The runner uses one BLAS thread. A failed check raises an assertion and exits with a nonzero status. Numerical comparisons use the precision stated beside each check. Printed decimals are rounded.

| Where to start | What it exercises | Checks |
| --- | --- | ---: |
| [Exponent slopes and transfer amplitudes](#exponent-slopes-and-transfer-amplitudes) | Walk-count and susceptibility slopes, cylinder mean height and current | 2 |
| [Walks on the graph](#walks-on-the-graph) | Both opening walks, joining, projection, finite slabs | 9 |
| [Spin rows and link patterns](#spin-rows-and-link-patterns) | Local matrices, exchange, fusion, basis changes | 6 |
| [Real roots and scalar residues](#real-roots-and-scalar-residues) | Root equations, numerical integration and determinants | 9 |
| [Physical projection and renewal](#physical-projection-and-renewal) | Magnetic current, tagged polynomial, two initial half-edges and return laws | 7 |

In the tables, $a$ and $r$ denote absolute and relative tolerances in componentwise comparisons. “Relative norm” uses the Euclidean norm on vectors and its flattened equivalent on matrices, with a denominator floor of $10^{-13}$. Exact checks compare integer counts, paths or finite-field elements. Here $N$ counts the number of ports around a cylinder and $H$ counts rows of height. Each code block below shows the command at the shell prompt followed by its expected output.

## Exponent slopes and transfer amplitudes

![Measured walk-count and susceptibility slopes across finite windows, with dashed lines at the predicted exponents.](paper/figures/data-exponent-slopes.png)

The coefficient check uses the 106 exact counts of rooted honeycomb walks from Jensen's enumeration. The table is included so the checks run offline. The command also enumerates the first 17 counts directly on the graph. [Bundled table and attribution](checks/data/honeycomb_counts.txt) · [Jensen’s paper](https://doi.org/10.1088/1742-6596/42/1/016) · [OEIS A001668](https://oeis.org/A001668)

For the walk count, the observable is $b_n=c_n/\mu^n$, with the exact honeycomb value $\mu=\sqrt{2+\sqrt2}$. The check computes $\log(b_k/b_j)/\log(k/j)$ separately for even and odd lengths. The six secants agree with the reference values to absolute tolerance $10^{-8}$. At the two longest windows they are about 0.006 below the predicted $11/32$.

For susceptibility, let $s=(1-z/x)^{-1}$, where $x=1/\mu$, and take the log slope from $s$ to $2s$. The printed intervals enclose the secant of the **infinite** series. Their width measures the uncertainty from the unenumerated tail. Each nonempty prefix rules out one of the suffix’s three equiprobable first steps, giving $c_{m+n}\le(2/3)c_m c_n$. The finite-check section of the paper derives both tail bounds from this inequality. The code evaluates the polynomials in rational arithmetic, brackets $x$ between rationals $10^{-20}$ apart, and rounds the final endpoints outwards to five decimal places. As a holdout check, the program applies the coefficient bounds from the first 52 steps to all 53 known later coefficients. Assertions also check both displayed endpoints. On $s=6$ to $12$, finite-scale drift from $43/32$ is larger than the entire truncation interval. [Vector plot of both measurements](paper/figures/data-exponent-slopes.pdf)

```console
$ python -m checks exponent-slope
Walk-count target 11/32 = 0.343750
  n=12..24  slope=0.316432
  n=13..25  slope=0.315272
  n=24..48  slope=0.331358
  n=25..49  slope=0.330616
  n=48..96  slope=0.337693
  n=49..97  slope=0.337461
Susceptibility target 43/32 = 1.343750
  s= 3.. 6  slope in [1.32070, 1.32071]
  s= 6..12  slope in [1.31660, 1.31709]
  s= 9..18  slope in [1.31542, 1.32699]
  s=12..24  slope in [1.30039, 1.35635]
```

At each odd width the transfer command measures the mean tilted bridge height $m_N$ and the summed current $A_N$. It forms the magnetic left and right Perron vectors, normalizes the neutral cap’s empty component to one, then evaluates $m_N=N/(v^\mathsf{T}P_Nv)$ and $A_N=|v^\mathsf{T}P_NF\Psi|$. Here $v$ sums the singleton ports. It reports log slopes between $N-4$ and $N$ alongside predictions $1/4$ for the mean and $31/48$ for the current. The predictions are used only for comparison.

At width 5, the sparse transfer and its adjoint agree with a direct tensor contraction on a complex probe to relative tolerance $2\times10^{-12}$. Perron and cap residuals use $2\times10^{-11}$. An independent evaluation of the Bethe roots checks the row eigenvalue and $2\sqrt{2}A_N^2m_N/N=d_N$ to relative tolerance $2\times10^{-10}$. At every displayed width, a separate positive matrix on port connectivities checks both the row eigenvalue and $m_N$ to relative tolerance $2\times10^{-10}$. At widths 3, 5 and 7 the first-return calculation also checks the mean by summing over heights.

```console
$ python -m checks transfer-amplitudes
N   rho_N       m_N         A_N
 3  0.82973417  1.02838081  2.29650935
 5  0.89342465  1.09813819  3.28831331
 7  0.92247534  1.16278902  4.13841085
 9  0.93909673  1.21983198  4.90210346
11  0.94985527  1.27049040  5.60553879
13  0.95738616  1.31603741  6.26360607
widths  slope(m_N)  slope(A_N)
 3-> 7    0.144974    0.695058
 5-> 9    0.178801    0.679310
 7->11    0.195983    0.671357
 9->13    0.206437    0.666508
```

The default command covers widths 3 through 13. An optional larger run adds width 15 and the 11-to-15 slope. It solves a magnetic sector of dimension 1,704,510 at width 15. The reference run used about 0.46 GiB of resident memory through width 13 and about 3.2 GiB for the wider spin calculation. The following command repeats the rows above and adds these values.

```sh
python -m checks.width_amplitudes --max-width 15
```

| Last width | $\rho_N$ | $m_N$ | $A_N$ | Widths | Slope of $m_N$ | Slope of $A_N$ |
| ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| 15 | 0.96295170 | 1.35746293 | 6.88578024 | 11–15 | 0.213488 | 0.663227 |

## Walks on the graph

| Check | Assertion | Precision |
| --- | --- | --- |
| `portrait-walk` | Recover the two ends and bridge of the 235-edge example from its extreme singly crossed cuts. Check every edge and distinct vertex in integer coordinates. | Exact |
| `pivot-portrait` | Recover the cuts of the 6,000-step sample, check self-avoidance and honeycomb adjacency, and verify that each piece stays in its slab. | Exact |
| `split-counts` | Count disjoint ordered pairs of arms of lengths $i,j$ and compare with direct enumeration of walks of length $i+j$. | Exact |
| `polygon-arms` | Count pairs of arms forming a polygon and compare with independent counts of oriented rooted polygons, including the multiplicity of the second marked vertex. | Exact |
| `end-sewing` | Compare a convolution of two ends and a bridge with direct counts of walks having the required extreme crossings. | Exact |
| `bridge-renewal` | Factor bridges at their first interior singly crossed cut. Retain every integer coefficient by vertex length and terminal displacement. | Exact |
| `cap-renewal` | Factor paths from each vertex color into a cap and a bridge at the first singly crossed cut above the source. | Exact |
| `cap-lifts` | Lift cylindrical caps to planar ends, reverse the construction, and count by length, source color and final port. Exclude collisions after projection. | Exact |
| `slab-sources` | Compare the two initial half-edge masses from graph search with the spin row on twelve finite slabs. | $a=10^{-12},~r=10^{-11}$ |

<details>
<summary>Commands and expected output</summary>

```console
$ python -m checks portrait-walk
portrait-walk: 235 edges; singleton cuts [0, 1, 10]; recovered vertices 63 + 94 + 79

$ python -m checks pivot-portrait
pivot-portrait: 6000 edges; 6001 distinct vertices; 97 singleton cuts (outermost 21 and 239); recovered vertices 2018 + 1980 + 2003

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

</details>

## Spin rows and link patterns

| Check | Assertion | Precision |
| --- | --- | --- |
| `local-inversion` | Check the swap at zero and invert the local operator at four regular real or complex arguments. | Relative norm $2\times10^{-12}$ |
| `local-fusion` | Check two rank reductions against explicit cup insertions and verify their action on a third site. | Relative norm $2\times10^{-12}$, rank cutoff $10^{-11}$ |
| `yang-baxter` | Multiply the two orders of three local operators on all 27 spin words. | Relative norm $2\times10^{-12}$ |
| `row-commutation` | Test commutation at four unequal sites and check the separately implemented adjoint at three twists in each of three charge sectors. | Relative norm $2\times10^{-12}$ |
| `link-transfer` | Enumerate every row-edge subset, verify strong connectivity and a self-loop, construct both charge embeddings, and compare the full geometric and spin transfers. | Relative norm $3\times10^{-12}$, rank cutoff $10^{-11}$ |
| `dense-determinant` | Compare the occupied-site link determinant with its trigonometric product and test the predicted null direction at $\lambda=\pi/3$. | Log-modulus $a=3\times10^{-10}$, smallest/largest singular value $\le2\times10^{-12}$ at the singular angle |

<details>
<summary>Commands and expected output</summary>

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

</details>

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

<details>
<summary>Commands and expected output</summary>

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

</details>

## Physical projection and renewal

| Check | Assertion | Precision |
| --- | --- | --- |
| `magnetic-spectrum` | Compare the Perron eigenvalue with the three-term root formula and propagate the same eigenvector at three row arguments. | Relative norm $5\times10^{-9}$ |
| `current-residue` | Compute the normalized complex projected current from left and right eigenvectors and compare its modulus and phase with the ordinary-residue ratio. | Relative norm $5\times10^{-9}$ |
| `ward-identity` | Compare the two cap contractions at heights 0 through 6, then check the rank-one projection and positivity of its seed mass. | Relative norm $5\times10^{-9}$ |
| `tagged-polynomial` | Verify the plotted zeros, their phase winding, the leading coefficient and the seven marked real shifts at width 13. Compare both normalized half-edge masses from two-tag fusion with direct spin insertions. | Winding and scaled leading coefficient $a=2\times10^{-12}$, zero residual $a=2\times10^{-13}$, each mass $r=2\times10^{-10}$ |
| `tagged-germs` | Recover each positive localized source from the spin row, and compare the sum-to-difference ratio with the two-tag prediction from the roots. | Relative norm $5\times10^{-9}$ |
| `remote-projection` | Solve for the caps on the longer chain and isolate the tagged projection. Check the normalized coefficient first as the separation $B$ increases at each detuning, then as the detuning decreases. | Cap equations $2\times10^{-11}$ relative, $B=13$ references $a=10^{-6}$, last sample within $2\times10^{-4}$ of 1 |
| `renewal-plateau` | Compare singleton returns predicted by the row with direct enumeration, check renewal convolution, the truncated mean and the large-height plateau through $16N$ rows. | $a=6\times10^{-12}$ on renewal identities and enumerated masses |

<details>
<summary>Commands and expected output</summary>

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

$ python -m checks tagged-polynomial
N=13: 24 simple zeros on two columns; paired factors and leading coefficient agree.
Two-tag fusion and spin transfer: up/A=0.21847930, down/A=0.19175779, total/A=0.41023709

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

</details>

## Rebuild the figures and paper

The ten standalone figures are included under [paper/figures](paper/figures). The geometry renderer needs pdfLaTeX, TikZ, the `standalone` class and Latin Modern fonts. The data renderer uses the pinned Python environment. The reference TeX toolchain is TeX Live 2025, with pdfTeX 1.40.26 and PGF/TikZ 3.1.10.

Panel (b) of Figure 1 uses seed `739281`. Starting from a honeycomb zigzag, the sampler makes 104,500 pivot proposals and accepts 17,247. We chose this sample and its orientation for the visibility of all three pieces. The renderer reads the saved step sequence. To regenerate that sequence from the seed, run the command below from the repository root. [Sampler](checks/sample_portrait.py) · [6,000-step sequence](checks/data/pivot-6000.txt)

```console
$ python -m checks.sample_portrait
Figure 1(b): 6000 edges, seed 739281, 17247/104500 proposals accepted
```

From the repository root, these commands regenerate the walk illustrations and numerical plots.

```sh
python paper/figures/render_geometry.py
OPENBLAS_NUM_THREADS=1 python paper/figures/data_plots.py
OPENBLAS_NUM_THREADS=1 python paper/figures/tagged_source.py
```

| Renderer | Figures |
| --- | --- |
| [Proof roadmap artwork](paper/figures/proof-roadmap.tikz) | [From the cylinder current to the counting exponent](paper/figures/proof-roadmap.pdf) |
| [Geometric constructions](paper/figures/render_geometry.py) | [The same two cuts at two scales](paper/figures/walk-portrait.pdf) · [Cylinder and lift](paper/figures/cylinder-lift.pdf) · [Four-bridge decomposition](paper/figures/four-bridges.pdf) |
| [Finite-system plots](paper/figures/data_plots.py) | [Root quantiles](paper/figures/data-root-quantiles.pdf) · [Escape of the last root](paper/figures/data-twist-escape.pdf) · [Residue accounting](paper/figures/data-residue-accounting.pdf) · [Cylinder renewal](paper/figures/data-cylinder-renewal.pdf) · [Exponent slopes](paper/figures/data-exponent-slopes.pdf) |
| [Tagged-amplitude map and cylinder rims](paper/figures/tagged_source.py) | [From the whole rim to one midpoint](paper/figures/tagged-source.pdf) |

The map samples the phase of $J(z)/J(0)$ on a 1600-by-800 grid. Its contours, zero markers, real shifts and cylinder diagrams are vector graphics. The seven diamonds show the shifts entering $F_-$, and the local mass comes from the fused pair $(z,w)=(-3\pi/8,0)$. The `tagged-polynomial` command checks the reading shown in the figure.

The four PNG previews used in the README and author’s account were exported from the vector PDFs with Poppler 26.05.0. Run this from the repository root.

```sh
for figure in walk-portrait tagged-source proof-roadmap data-exponent-slopes; do
  pdftoppm -png -singlefile -r 240 -aa yes -aaVector yes "paper/figures/$figure.pdf" "paper/figures/$figure"
done
```

The two-source port diagram is drawn directly in the manuscript with TikZ. To compile the paper and its appendix, run `latexmk` from the paper directory. It reruns pdfLaTeX until the cross-references settle.

```sh
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error honeycomb-counting-exponent.tex
```

The paper and the standalone roadmap use the same TikZ artwork. After building the paper, run the following commands from the paper directory. The standalone version reads the theorem and equation numbers from the manuscript and links back to its PDF.

```sh
cd figures
latexmk -pdf -interaction=nonstopmode -halt-on-error proof-roadmap.tex
```

The distributed PDFs use a fixed build timestamp. To use the same
timestamp, set `SOURCE_DATE_EPOCH=1796428800` and `FORCE_SOURCE_DATE=1`
in the environment when running `latexmk`.

## Citation and data credits

Arhan Kavuklu, *The counting exponent for self-avoiding walks on the honeycomb lattice*, preprint. When reporting a numerical result from this repository, please identify the commit and the command you ran. [Citation metadata](CITATION.cff)

The reference counts for lengths 0 through 105 come from Iwan Jensen’s enumeration, via Hugo Pfoertner’s table for OEIS A001668. The bundled table retains the OEIS Foundation and contributors’ CC BY-SA 4.0 notice and records its formatting changes. [Data and attribution](checks/data/honeycomb_counts.txt) · [OEIS A001668](https://oeis.org/A001668)
