# Exact review of the replacement witness

**Verdict.** The replacement is feasible for the 55,960 inequalities, including the stated matrix and continuous extensions. It violates 1,986 of the 6,000 additional signed matrix tests having at least one occupied parallel label. It also violates some continuous comparisons if those are extended beyond the vacant-input claim. These facts concern this artificial point alone.

## Replay

From this directory run the following with the directory containing the previous conditional proof as the argument. It should contain `evidence/conditional-point.json.gz`, `prior/` and `upgrade.py`.

```sh
python -B check_point.py /path/to/conditional-proof
python -B check_occupied.py /path/to/conditional-proof
```

Use Python 3.11 or later, assertions enabled. Neither script uses a solver. The first script writes `minors.csv` locally. Its `--quick` option needs only the raw point. The second script is a separate test of a stronger claim. The saved logs are `check.log` and `occupied.log`.

The ordered census uses its own orbit construction, raw point and permutation expansion of all principal determinants. During setup I saw aggregate assertions in the upstream replay file. I did not use those numbers to determine any entry or classification. I first computed the full census without the diagnostic script, the published table or the report's tally. A subsequent comparison agreed in every field of all 6,400 published rows. I used the supplied generators to specify the inherited sparse system, bypassing the supplied primal, dual, cone and continuous verdicts. This checks the specified relaxation. It does not rederive the physical validity of every inherited inequality.

## Which entries enter the form

Use the cyclic boundary convention for the marked square. Write labels as $(0,+,-,H)$, with $H$ grouping Dynkin degree at least two. The bond reflection normal to the marked edge exchanges the legs. For an interior face it reverses the induced boundary orientation. The complex conjugation in the reflection form compensates exactly, so the two leg indices have the **same** sign convention. Reversing just one of the leg indices would compute a different form. Both parallel marks and six exterior faces are crossing factors. Each prescribed representation gives a positive kernel by its matrix coefficient expansion, including the dual. Products and sums with nonnegative weights preserve positivity, so an occupied parallel label is allowed. This reasoning assumes the original intact integral with these crossing projections. It does not justify prescribing arbitrary data on the reflection plane.

Each histogram is an ordered four-tuple counting three exterior labels, in order $(0,+,-,H)$. There are 20 choices. For fixed $(e,c,g,h)$, the entries are
$$
 M_{ab}=x_{J(e,c,a,b,g,h)}/N.
$$
Each coordinate is a mass for one **ordered** word with its histograms already summed. No extra orbit or multinomial weight and no division by the conditioning probability belong in this formula. I generated the equivalence classes by exchanging legs, exchanging the marks together with their histograms, and globally conjugating every sign including both histograms. In lexicographic first-occurrence order, the coarse vacancy-count columns start at zero-based offset 7,586 with width 760. The signed histogram columns start at 8,346 with width 16,424. All generated IDs match the supplied keys. Every ordered projection to the coarse vacancy counts and both total masses agree with the original normalization
$$
 N=479999999999999670440000.
$$
The 7-class table starts at 26,642 and its total also equals $N$.

## Arithmetic of the witness

All 44,720 raw entries are strictly positive. All 12,602 homogeneous equations hold. All 55,960 inequalities are strict at the stored point. Its raw objective is
$$
 4020000000000000000/11999999999999991761>0.335.
$$
For fixed remaining entries, take the maximum of the 302 objective lower bounds. There is no objective coefficient in an equality or in normalization. At the resulting value
$$
 y=401999928531080705644085549/1199999999999999176100000000<0.335,
$$
only inequality 12,717 (zero-based, family `sec`) is tight. Rechecking the entire system after clearing denominators yields the same equations and 55,959 strictly positive slacks. This distinction matters for the quoted strict upper bound. Changing only the objective leaves every matrix and cap comparison below unchanged.

I independently expanded the 4,422 positional orbit masses into all $18^4$ words, dividing by each orbit size, and reconstructed the 256 ordered $16\times16$ matrices. I also reconstructed all 256 ordered signed cube slices, decoding a signed entry as $2x_j-N$ in raw units when none of the three opposite pairs agrees. Their projections give the signed square masses. Both families agree with the supplied 34 representatives each and remain positive definite after subtracting $10^{-11}I$. The arm check uses exact integer Schur complements. The 4-by-4 checks use all 15 principal minors. Every one of the 400 vacant-input histogram matrices remains positive definite after subtracting $10^{-12}I$.

## Ordered counts

Here $p=M_{00}$, $S=\sum_{a\ne0}M_{0a}$ counts a single specified placement, and $O=\sum_{a,b\ne0}M_{ab}$. Binary means $pO<S^2$. The next column tests $p-2S+O<0$. The last three columns partition the PSD failures by smallest order of a negative principal minor. Each row covers 400 ordered histogram pairs.

| Marks | Fail PSD | Binary | $p-2S+O<0$ | Order 2 | Order 3 | Order 4 |
|---|---:|---:|---:|---:|---:|---:|
| 0,0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 0,+ | 191 | 96 | 62 | 158 | 22 | 11 |
| 0,− | 191 | 96 | 62 | 158 | 22 | 11 |
| 0,H | 158 | 61 | 52 | 112 | 34 | 12 |
| +,0 | 191 | 96 | 62 | 158 | 22 | 11 |
| +,+ | 118 | 14 | 10 | 100 | 16 | 2 |
| +,− | 147 | 100 | 64 | 128 | 13 | 6 |
| +,H | 77 | 25 | 17 | 66 | 8 | 3 |
| −,0 | 191 | 96 | 62 | 158 | 22 | 11 |
| −,+ | 147 | 100 | 64 | 128 | 13 | 6 |
| −,− | 118 | 14 | 10 | 100 | 16 | 2 |
| −,H | 77 | 25 | 17 | 66 | 8 | 3 |
| H,0 | 158 | 61 | 52 | 112 | 34 | 12 |
| H,+ | 77 | 25 | 17 | 66 | 8 | 3 |
| H,− | 77 | 25 | 17 | 66 | 8 | 3 |
| H,H | 68 | 33 | 18 | 62 | 4 | 2 |
| **Total** | **1,986** | **867** | **586** | **1,638** | **250** | **98** |

Of the 4,414 passing matrices, every one is positive definite. The full determinant is negative in only 1,868 cases. Checking just that determinant would miss 118 failures. At least one vector in $\{-1,0,1\}^4$ separates 961 cells. The 6,400 ordered cells have 1,676 distinct column multisets, 518 of which fail. The ordered and reduced counts should be kept separate.

The companion CSV lists the 15 exact raw minors per cell, in increasing order of size and then lexicographic order. For a column `M012` use rows and columns $(0,+,-)$, and divide the raw determinant by $N^3$. In general a minor of order $r$ has denominator $N^r$. The raw binary determinant has denominator $N^2$, the two quadratic columns have denominator $N$, and the four digits in each histogram retain leading zeros.

## Two separators

For $(e,c)=(0,+)$, $g=(2,0,1,0)$, $h=(1,0,1,1)$, let $B=11999999999999991761$. The three masses give
$$
 B(p,S,O)=(2996896055941680,2675852488133808,1436882126779632).
$$
The direction $(1,-1,-1,-1)$ has value $-917926793546304/B$. The first negative principal minor, on indices $(0,-)$, is $-1177519934918655890513724641040/B^2$.

A separate example shows the information lost by grouping the signs. Take $(e,c)=(+,+)$, $g=(1,1,0,1)$, $h=(1,1,1,0)$. Here $B^2(pO-S^2)=1257511795869987562181853168>0$. The entries $M_{++},M_{+-},M_{--}$ use zero-based columns 16,547, 16,757 and 17,177. Their numerators over $B$ are $18092437543128,805179041678508,280194586860$. The vector $(0,1,-1,0)$ gives $-1591985451227028/B$ despite the positive binary determinant.

## Continuous support and pairing tests

I recomputed the spectral enclosures by a 62-step walk in the SU(3) dominant chamber. For the two Taylor series with weights $1/n!$ and $n/n!$, the dimension-weighted multiplicities at length $n$ sum to $6^n$. This gives geometric remainder bounds using successive ratios at most $6/64$ and $6/63$, respectively, from the first omitted term. Both directed coefficient bounds and their means pass through Dynkin degree 11. At degree at least 12, a deficit at fundamental multiplicity $k=0,1,2$ is paired with $(k+4,l-2)$ in the mixed expansion. Each of the two dual factors embeds into two fundamental factors and the three image classes are disjoint. For $C=3t(1+a_i)$ the required weight inequality is
$$
(12-k)(11-k)(k+4-C)>(C-k)(k+1)(k+2)(k+3)(k+4).
$$
The opposite direction exchanges $k,l$. The mean uses $k+l\ge12$ on this tail.

With both marks vacant, the 238 cap columns comprise two entries per one of 119 orbits. Summing in ordered multiplicity gives raw totals 18486840426435983040000 and 940915319374923360000. Each total agrees with the corresponding signed cube projection. Grouping by the two vacancy counts gives the seven-class cap masses. No second copy is added.

Write $f,h$ for the one-leg fundamental and higher masses, $o$ for both legs active, and $G=aD_F+bD_H$. For the four gain pairs $(0.2965,0.5935)$, $(0.3634,0.7063)$, $(1,1)$ and $(0,1)$ the desired bound for $R>0$ is
$$
G\ge L(R)=\frac{aR f}{a+R}+\frac{bR h}{b+R}-\frac{R^2 o}{4(a+R)}.
$$
Its basis is the positive two-by-two slices. They imply $S_i\le(\sqrt{x_i}+\sqrt{b_i})^2$ and $\sum_i b_i+z\le\sqrt{zo}$, with $D_i=x_i+z_i$ and $z=\sum_i z_i$. Applying weighted Cauchy–Schwarz, summing over classes and completing the square in $\sqrt z$ gives the displayed bound. This uses both active cap classes in $o$ even for the last gain pair.

I cleared $4(a+R)(b+R)$ from $G-L(R)$ and obtained the polynomial in ascending powers with coefficients
$$
4abG,\quad 4[(a+b)G-ab(f+h)],\quad 4(G-af-bh)+bo,\quad o.
$$
For $a=0$ divide out the positive factor $R$. For degree $n$ put $R=s/(1-s)$ and multiply by $(1-s)^n$. The coefficient of $R^i$ divided by $\binom{n}{i}$ is then the Bernstein coefficient on $[0,1]$. Dyadic subdivision to depth at most seven establishes strict positivity in all 1,600 signed histogram and 64 vacancy-count comparisons. This proof avoids approximating a maximizer.

For vacant inputs the output weight per mark is $1/t$. Define $P_+$ by four positive central labels at the fixed exterior data. Use $P_-=P_+$ for the directed test, and four negative central labels at those data for the mean. Simultaneous conjugation handles the exterior signs. Put
$$
z=36t_{\rm hi}^6(p+G)^2-p(P_++P_-).
$$
Checking $z<0$ or $z^2<4p^2P_+P_-$ proves the strict square-root comparison with the average **before** squaring. All 800 signed and 32 count-based comparisons pass. The original scalar support, rotated Cauchy and square and four-trial envelopes also hold strictly.

## Additional test beyond the stated witness

For an occupied input, the certificate contains selected directions and trial parameters. I separately checked what happens if the directed and mean split comparisons are required for every positive support parameter and every positive pairing weight. The signed histogram inputs here are $0,+,-$ and the count-based ones run through the first six classes. At least one mark is occupied.

For each output pair bound $w_{iI}=d_I^2 A_i/(3d_i^2 A_I)$ from both sides, then enclose the sum of $\sqrt{pP_{IJ}w_{iI}w_{jJ}}$ using integer square roots. For the mean include a second sum with *both* input marks and exterior histograms conjugated, then divide by two. Divide the result by $3t^2$ and subtract $p$ to get an interval for the permitted gain $H$. The same cubic calculation with $G$ replaced by the lower endpoint proves a pass. An explicit rational $R$ violating the upper endpoint proves a failure. Every case was resolved, with no gap from interval uncertainty.

| Inputs | Each mode tested | Directed failures | Mean failures |
|---|---:|---:|---:|
| Signed histograms | 3,200 | 394 | 426 |
| Seven classes, vacancy counts | 560 | 124 | 146 |

For example, $(e,c)=(+,+)$, $g=(0,2,0,1)$, $h=(0,3,0,0)$, and $R=1$ violate the directed comparison by more than $0.000283223482$ and the mean by more than $0.000272604522$ on the normalized gain scale. This tests an added continuous family beyond the published finite occupied-input comparisons. These are counts of comparisons, with possible overlap among directions, matrices and cells. They cannot be added to the matrix census.
