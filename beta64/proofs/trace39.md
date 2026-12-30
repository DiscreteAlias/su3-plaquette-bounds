# Complex traces on the four incident faces

The [real four-face witness](plane38.md#measuring-the-increase-after-readjustment) failed a [single phase test](phase38.md). Excluding a point leaves open whether a different assignment could achieve its score. Here five certificates settle that question for the joint complex data.

## The continuous program

Use the [site reflection](delete35.md) at $b=32/5$, fixing the planes and marking the same time link. Write $\chi_i=\operatorname{Tr} V_i=s_i+i t_i$ for each of the four fixed incident faces, with the two opposite pairs numbered $(1,2)$ and $(3,4)$. Use the outgoing convention on every face. The trace region is

$$
 D=\{e^{i a}+e^{i b'}+e^{-i(a+b')}:a,b'\in\mathbb R\}.
$$

Each pair of angles gives a diagonal SU(3) element. Conversely the eigenvalues of any SU(3) element have this form. Put $w(s)=\exp((32/5)s/3)/c$ with the same Haar normalization as before.

Let $\psi$ be the seven conditional axial labels of the positive half. Their values occur in conjugate pairs or are real. If $E,O$ are the [sum and difference columns](../src/boundary35.py), then $\phi=(E^T\psi,-i O^T\psi)$ is a real vector with five even and two odd entries under charge conjugation. In the physical construction the common positive matrix measure is

$$
 dN = \mathbb E\left[
 \frac{\phi\phi^T}{\prod_{j=1}^4 w(s_j)}
 {\bf 1}_{(\chi_1,\ldots,\chi_4)\in d\boldsymbol\chi}\right].
$$

In the relaxation minimize the usual plaquette score over the full earlier linear system and **one** positive symmetric matrix measure on $D^4$. Require every entry of each product moment to match the vertex data, using the seven functions

$$
 h(s,t)=(1,s,s^2,w(s),t^2,t,st).
$$

The first four span the previous four functions in the centered variable $z=(4s-3)/9$. Projecting onto real traces recovers the [entire previous program](plane38.md), including its two axial blocks and every mixed product. The change of sign from dividing the odd coordinates by $i$ cancels in their Hermitian outer product. Write $m_{\mathbb C}$ and $m_4$ for the complex and real infima. In particular $m_{\mathbb C}\ge m_4$.

## Matching rule and symmetry

For each component $h_j$ expand $h_j/w$ in the seven original plane labels $q$. Call the coefficient row $R_j$. The first six labels are $q_i=\alpha_i\chi_i/w$ in representation order $(1,3,\bar3,6,\bar6,8)$, and the seventh satisfies $\sum_i q_i=1$. Thus $R_w$ is all ones. For the polynomial terms one divides the character coefficients by the corresponding $\alpha_i$ and sets the seventh coefficient to zero.

More explicitly, put $X=\chi+\bar\chi=2s$ and $Y=\chi-\bar\chi=2it$. The [character identities](phase38.md#two-evaluations-from-vertex-masses) give $X^2$, $Y\bar Y$, and $XY$ in the six resolved labels. The six polynomial rows have full rank. The checker evaluates their integer determinant after removing scalar factors. Together with $w$ these functions recover every single-slot label.

Let $C_{adklmn}$ be the ordered mass with the second axial label conjugated, as [before](plane38.md#matching-the-data). Include the division by orbit size. Put $U=[E,-iO]$. For a product indexed by $j=(j_1,\ldots,j_4)$ its prescribed matrix is

$$
 U^T\left[\sum_{klmn} C_{adklmn}
 R_{j_1 k} R_{j_2 l} R_{j_3 m} R_{j_4 n}\right]_{ad}\overline U.
$$

The same 1,523 vertex coordinates occur throughout. The matrix is real by simultaneous conjugation and symmetric by the axial exchange symmetry with the indicated conjugation. In particular a term linear in $t$ between the two sectors has two factors of $i$ of opposite signs when the odd index is second. Dropping those entries would lose the [earlier obstruction](phase38.md).

There are $7^4=2401$ ordered products. Average within each opposite pair and over exchange of pairs. This is allowed because the data and the domain have these symmetries. There are 28 unordered pairs of functions, 18 even and 10 odd. Pairing these leaves 406 classes.

| Product parity | Classes | Entries retained per class | Total |
|---|---:|---:|---:|
| Even | 226 | 15 and 3 within the two sectors | 4,068 |
| Odd | 180 | 10 between the two sectors | 1,800 |
| Both | 406 | | 5,868 |

The remaining entries vanish by charge conjugation. These counts refer to moment entries before dependencies in the vertex data. The [checker](../src/trace39.py) enumerates the ordered products and verifies the parity split.

## Pricing the measure without choosing its support

For each test select a subset of the four slots, called T. Take the modulus square of a linear combination of the seven axial labels multiplied by products of $(1,\chi,\bar\chi)$ in the T slots. In each other slot use either $w$ or one of the nonnegative [Hermite remainders](delete35.md), written D. This defines an everywhere positive semidefinite matrix test in the real axial coordinates by taking the real part of an outer product and multiplying by nonnegative scalar factors.

Every term is in the common moment list. In a T slot the square uses only polynomials of degree at most two in $(s,t)$. In a D slot the scalar remainder lies in the span of $(1,s,s^2,w)$. Integrating against $N$ therefore gives a necessary inequality on the vertex data. Summing the tests with nonnegative multipliers gives a single matrix price valid on **all** of $D^4$, including off-grid traces. The rank directions are a restriction on the price search. Passing a finite collection of these tests does not establish existence of a representing measure.

For example the product $\chi^2=(X^2-Y\bar Y+2XY)/4$ retains the odd function $st$. The checker rebuilds all nine conjugated products from this basis and checks the result against the character tensor. For the two kinds of slot layouts it then uses [directed character products](../src/proved.py) or [directed interpolation weights](../src/delete35.py). In both calculations rounding each projected coefficient upwards weakens the inequality since the original masses are nonnegative.

## Readjustment and lower bounds

In discovery we minimized the maximum of four earlier linear price estimates on the vertex simplex. We released 36 earlier vertex prices, kept the previous 123 supporting inequalities available, and extracted new directions from negative eigenvectors at successive trial assignments. The first and second certificates keep the directions with positive price at the 20th and 42nd linear solves. They give 123 distinct rows in total. Only 50 of those rows fail at the original four-face point. The others help constrain alternative assignments.

The [price reconstruction](../price39.py) converts the multipliers back to the full system. It removes the maximum column excess on the vertex variables with their signed normalization identity and pays all remaining positive column errors using the original rows. The final integer checks cover every earlier variable with no fixed value assigned to the previous witness. These arguments do not assume that the numerical search reached an optimum.

| Certificate | New directions | Positive inequality prices | Strict lower bound on $m_{\mathbb C}$ |
|---|---:|---:|---:|
| [First](../data/prelim39.zip) | 51 | 156,723 | 0.50248794925187 |
| [Second](../data/joint39.zip) | 72 | 156,741 | 0.50248833705790 |

Two integer calculations give the second charge bound

$$
 y_{\rm charge}\ge\frac{19856537815823183626904}{50000000000019462763379}.
$$

Subtracting the earlier **feasible upper endpoint** yields

$$
 \boxed{m_{\mathbb C}>0.50248833705790},\qquad
 \boxed{m_{\mathbb C}-m_4>0.00000132057419}.
$$

The increase over the earlier **lower certificate** is 0.00000306495665 at the displayed precision, or about 0.012122% of its remaining gap to 0.52776954201452. The physical interpretation remains conditional on the [analytic arguments](README.md). No physical upper bound is implied.

## Using the boundary of the complex trace region

A further pair of tests uses the discriminant of the characteristic polynomial. Write $L=2s+3$ and $H=|\chi|^2+12s+9=10+6X+\chi_8$, where $\chi_8$ denotes the adjoint character. The minimum real trace gives $L\ge0$. For eigenvalues $\lambda_j$ with product one, expansion of the discriminant of $u^3-\chi u^2+\bar\chi u-1$ gives

$$
4L^3-H^2
=27-18|\chi|^2+8\operatorname{Re}(\chi^3)-|\chi|^4
=\prod_{j<k}|\lambda_j-\lambda_k|^2\ge0.
$$

Indeed each absolute square is $-(\lambda_j-\lambda_k)^2/(\lambda_j\lambda_k)$ on the unit circle. Thus for any real $\rho$,

$$
 P_\rho=L^2+\rho^2 L+\rho H
 \ \ge\ L(\sqrt L-|\rho|)^2\ \ge\ 0.
$$

The [checker](../src/edge39.py) expands this polynomial in the original six characters. The two tests use $\rho=-49/20$ on both members of one opposite pair and a modulus square on the other pair. Their products stay in the same seven-function basis. The proof applies on the closed region, including its cusps.

In the next search we kept the earlier linear prices available and added these boundary tests to the search over square directions. The [third certificate](../data/edge39.zip) uses 75 further directions with positive multipliers, including both boundary tests. Only 34 of these 75 reject the real four-face point. Both integer evaluations on 171,154 inequalities, with 156,744 positive prices, give

$$
 y_{\rm charge}\ge\frac{19856563773556200200040}{50000000000019462763379},
 \qquad m_{\mathbb C}>0.50248840850002.
$$

Consequently $m_{\mathbb C}-m_4>0.00000139201631$. The lower endpoint moved up by 0.00000313639877 from the real program. This closes about 0.012405% of the gap from 0.50248527210125 to 0.52776954201452. The difference between the last two certificates also reflects freedom to choose new directions. It does not isolate the contribution of the two boundary tests.

The [full feasible point](ceiling39.md) proves an upper endpoint for the complex minimum, including all individual lattice rows. The [full moment comparison on the projected system](projection39.md) gives a complementary limit on what can be obtained with the earlier combinations of the other lattice constraints.

## Repricing after a joint lattice fit

The [full feasibility calculation](ceiling39.md) uses every one of the 5,868 moment entries in the same search as the linear constraints. Its exact witness is an upper bound on the relaxed minimum. To find useful lower prices efficiently we also ran a separate [linear search](../solve39.py) that kept all 46,052 earlier coordinates free.

This second search uses 10,297 nonnegative weights on common four-face sites with real seven-component axial vectors, in the [saved support](../search/support39.npz). It retains the 990 entries from the real program. Adding $t_i^2$ with spectator weights $\prod_{j\ne i}w(s_j)$ contributes 18 entries. The analogous $t_i$ and $z_i t_i$ add 10 each, all between the sectors. Average over $i$ using face symmetry. One set of weights matches all 1,028 entries. The earlier 123 complex tests are also present, including mixed tests. This smaller moment list is used only to obtain candidate linear prices.

The linear search has 56,349 columns and 182,678 rows including the normalization. HiGHS 1.8.0 ran 130 interior point iterations. It omitted 669,839 small entries, reported a relative primal-dual gap of about $6.60\cdot10^{-7}$ and returned an imprecise result. The [trial](../search/trial39.npz) has a numerical score near 0.50249689 and some negative coordinates. This score is neither endpoint of the bracket.

For the lower certificates we **discard** the support, all matching multipliers and all other rows of this trial beyond the original 181,404. Clip negative inequality multipliers to zero. Use the resulting linear combination as a fifth option alongside the four older options. Normalize by the charge coefficient and release the same 36 vertex multipliers. The final search used approximately 63.70% of the option derived from the real four-face fit and 36.30% of the newly obtained option. The integer reconstruction checks the result on every column and need not trust the linear solver.

We iterated 100 times between separating negative directions and refitting the vertex prices with the earlier rows available. The next 90 solves retained the 85 newly priced directions and added a finer search over left-endpoint Hermite contacts. Contacts at $-1/20$ and $-2/20$ supplied many of the final directions. The [recorded prices](../price39.py) use the same everywhere valid character squares and scalar remainders as above. All 158 additional directions act on the original vertex variables. No restriction to a finite set of physical traces survives in the lower bound.

| Certificate | Further directions | Negative at the real witness | Positive inequality multipliers | Strict lower endpoint |
|---|---:|---:|---:|---:|
| [After the lattice fit](../data/full39.zip) | 85 | 48 | 156,762 | 0.50249207414271 |
| [Finer contacts](../data/fine39.zip) | 73 | 40 | 156,757 | 0.50249267916273 |

The two integer checks give a final charge bound of

$$
 y_{\rm charge}\ge\frac{4964528868358135892907}{12500000000074956012422}.
$$

Thus the increase of the **certified floor** over 0.50248527210125 is 0.00000740706148 at the displayed precision. This closes roughly 0.029295% of the original gap. More importantly the new certificate beats the **feasible real upper endpoint** of 0.50248701648371, giving

$$
\boxed{m_{\mathbb C}>0.50249267916273},\qquad
\boxed{m_{\mathbb C}-m_4>0.00000566267902}.
$$

The [simultaneous upper witness](ceiling39.md) leaves more than 85.16% of the remaining gap to 0.52776954201452 outside the reach of this relaxation.
