# Joint insertion prices for the four spatial paths

## Hypotheses

Use the inherited Wilson slab, isotropic space-time symmetry, and the real fundamental Fourier comparison at $\beta=32/5$, on an even periodic hypercube of side $L\ge4$. The path operators are those of path31.md. The argument here needs the full sixteen ordered temporal masks and the spatial faces in the *same* conditional tensor. It permits signed entries when the temporal and spatial masks are both unmatched.

For each parallel occupancy mask $d$ with the central label vacant write $P_{ab}=W_0(d,a,b)$. Given two spatial masks $s,l$, write $A^{sl}_{ab}$ for the corresponding four-path character integral. All three spectator paths remain present when marking the fourth. At fixed exact spatial labels the axial reflection argument represents $A^{sl}$ as a positive semidefinite matrix on the temporal masks. At one endpoint each of the four marked spatial factors is a positive character kernel between the reflected half links after bond gauge fixing. Their product remains positive. Spatial coarsening sums these matrices. Swapping the axial and time directions and summing either pair gives

$$
 \sum_{s,l}A^{sl}=P,\qquad \mathbf1^\top A^{sl}\mathbf1=P_{sl}.
$$

Only these consequences of the tensor are required. All sums use ordered masks. Each source may use a different $d$.

## One square completion across every active path

Select a nonempty set $J$ of bits absent from $d$. For each $i\in J$ take a nonnegative column $x_i$ on the sixteen masks, vanishing on masks that contain $i$. Write $X=[x_i]$, $D_{sl}=\mathrm{diag}(\mathbf1_{i\in s}+\mathbf1_{i\in l})_{i\in J}$. Define

$$
 M_d=\sum_{s,l}\mathrm{Tr}(A^{sl} X D_{sl} X^\top).
$$

For a symmetric positive definite matrix $L$ and vector $k$, positivity of
$(X-\mathbf1 v^\top)(L+D_{sl})(X-\mathbf1 v^\top)^\top$
with $v=(L+D_{sl})^{-1}k$, contracted with $A^{sl}$, gives

$$
 M_d \ge B_d=
 -\mathrm{Tr}(L X^\top P X)+2k^\top X^\top P\mathbf1
 -\sum_{s,l}P_{sl}\,k^\top(L+D_{sl})^{-1}k .
$$

A diagonal $L$ only uses the individual path marginals. Off-diagonal entries couple the profiles through the same spatial and temporal labels. No additional symmetry of the chosen price is assumed.

Take $h^2=H$ from the fundamental COST in adjacent30.py and $\eta$ from conditional30.py, so $0<h\le3\sqrt2\,t^3$ and $0<\eta\le t'/t^2$. For the real unit trace creation map $B_i$ on the active square, write $b_{iab}$ for its real expectation with the other wings marked by $d,a,b$. Then

$$
 \sum_{i\in J,a,b} x_i(a)x_i(b)\,b_{iab}
 \ \ge\ h\left(\mathrm{Tr}(X^\top P X)+\tfrac12\eta M_d\right).
$$

Indeed the marked input has the four active links empty. The transfer contributes $t^2$, and the response of the normalized real character in the exact spatial Fourier block $S$ is $3\sqrt2\left(t+(t'/t)g_S\right)$ with $g_S\ge\mathbf1_{S\ne0}$ by the inherited energy comparison. One may average the two ends since the real expectation is unchanged under adjoint. At each fixed spatial label the weight $x_i x_i^\top$ gives a nonnegative contraction. Thus reducing each spectral coefficient and then summing into the two occupancy classes is valid even when individual entries are signed. Lower $h$ and $\eta$ before substituting the potentially signed bound $B_d$.

## One output Gram test across source masks

Use several source masks $d$, each once. Group the insertions by common output $(t,a,b)$, where $t=d\cup i$ and $a,b$ now include $i$. In this display $t$ is a bit mask. For sources reaching that output let $F_i=x_i(a\setminus i)x_i(b\setminus i)$, $p_i=W_0(t\setminus i,a\setminus i,b\setminus i)$. For any $w=w_{tab}>0$ where a term is present, expand the squared norm of $\sqrt w\Pi_{tab}-h\sum_i F_i B_i/\sqrt w$ in the slab state. The preceding comparison gives

$$
 0\le \sum_{t,a,b}\left[
 w W_1(t,a,b)+H\sum_i(F_i^2/w-2F_i)p_i+
 \frac{2H}{18w}\sum_{i<j} F_iF_j Z_{ij}
 \right]-H\eta\sum_d B_d .
$$

Here $Z_{ij}$ is the real exchange in live31.py, summed over the two compatible remote masks. The spectator masks are $t,a,b$ with both active bits removed. The factor $18$ follows from the shared-edge Schmidt decomposition of the unit real trace. The two parameterizations in the checker use either the actual exchange, including its sign, or its upper bound $(p_i+p_j)/2$. The latter follows from the norm cap for the private-path isometry and is valid here since $F_iF_j\ge0$. The latter rows remain necessary after any readjustment of the transfer variables.

## A small separation on the incoming assignment

Choose $d=5$, $J=(2,8)$, $x_2=e_0+e_8$, $x_8=e_0+e_2$ and
$$
 L=\begin{pmatrix}3.45&-2.6\\-2.6&3.45\end{pmatrix},\quad
 k=(0.54,0.54)^\top.
$$
The two outputs have distinct parallel masks $7,13$. Use the same two by two price matrix in arm order $(i,10)$ with diagonal $0.985,0.994$ and both off-diagonals $1.192$. In the normalization of the last inequality divided by $2H$, the computed joint demand is $0.00024059600807816\ldots$ and the supplied allowance is below $0.00022770524887813$. The inequality fails regardless of any exchange choices.

To test the role of the off-diagonal price, optimize the scalar demands separately at those same profiles. For each $i$ let $p_j$ sum $P_{sl}$ over spatial count $j=0,1,2$. Take $v_1=.264$, $v_2=.168$ and choose $v_0$ by $\sum_jp_jv_j=x_i^\top P\mathbf1$. Direct rational evaluation gives $\sum_jp_jv_j^2\le x_i^\top P x_i$. Hence every scalar demand with $\ell>0$ and $k$ real satisfies
$$
 -\ell x_i^\top P x_i+2k x_i^\top P\mathbf1-
 k^2\sum_j p_j/(\ell+j)\le\sum_j j p_j v_j^2.
$$
This follows by completing the three scalar squares. The sum of these upper bounds times $\eta/2$ is below $0.00019793074166886$. Even allowing all positive output prices, the minimized allowance is above $0.00022770505907613$ by downward square-root enclosures. Thus optimizing the separate scalar prices cannot recover this exclusion for the specified vectors. This says nothing about other profiles or other comparison families.

The short replay runs this test. The module [multipath32.py](../src/multipath32.py) checks positive pivots using fractions, rounds the inverse quadratic upper estimates upwards at denominator $10^{17}$ and rounds the resulting coefficients upwards on nonnegative columns. The 24 tests in multipath32.json include seven with the signed exchange columns.
