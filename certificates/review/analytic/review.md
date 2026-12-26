# Independent analytic review of the conditional SU(3) tests

## Verdict and scope

The signed leg matrix is positive semidefinite for **every** ordered pair of marks and every ordered pair of exterior histograms. This includes two different occupied marks and marks in the higher class. The split cap bound and projected trial survive the sign and normalization checks below. The trial weights require individual input irreducibles, whereas the matrix argument allows arbitrary unions of irreducibles. In particular, the higher bin is a legitimate matrix label. It has no single convolution eigenvalue that can be used as an input weight.

I reconstructed the proof from the finite lattice integral. The last two sections give stronger cap inequalities using the same marginal data, with two explicit comparisons to the old scalar family. I did not solve an optimization problem, audit the dual, or check a feasible point. The supplemental inequalities have no claimed effect on the reported numerical bound.

## 1. Geometry and positivity

Work on a four-dimensional isotropic periodic hypercube of even side $L\ge4$, with probability Haar measure and the Wilson single-face weight $v=e^{\beta\operatorname{Re}\operatorname{Tr}/3}/c$ normalized to integral one. Write

$$
v=\sum_\rho d_\rho\lambda_\rho\chi_\rho,\qquad
v_B=\sum_{\rho\in B}d_\rho\lambda_\rho\chi_\rho .
$$

Here $B$ is a representation class. Vacuum $0$ gives $v_0=1$, the intact symbol $*$ gives $v_*=v$, and activity $A$ gives $v_A=v-1$. Each insertion **replaces** the weight on that face. Tensor multiplicities give nonnegative coefficients. The character sums converge absolutely and uniformly, since each character is bounded by its dimension and the dimension sum at the identity is finite. The classes of the signed matrix are $0,+,-,H$, with $+=3$, $-=\bar3$, and $H$ the irreducibles of Dynkin degree at least two.

Use the cube $[0,1]^3$ in the ordered axes $(x,r,\tau)$ and let $z$ denote the fourth coordinate. Orient each face by the boundary of this ordered cube. In the coordinate order left after omitting the normal, the signs are

| Normal | Plane | Endpoint 0 | Endpoint 1 |
|---|---|---|---|
| $r$ | $x\tau$ marks | $+$ | $-$ |
| $x$ | $r\tau$ legs | $-$ | $+$ |
| $\tau$ | $xr$ caps | $-$ | $+$ |

The geometric signs in this table specify how to read the label. A representation can itself be either fundamental sign. At transverse sites $(r,z)=(0,0),(1,0)$ the oriented spatial edges point along $+x,-x$. The exterior sites $(0,1),(-1,0),(0,-1)$ use $-x$ and $(1,1),(2,0),(1,-1)$ use $+x$. Every marked and exterior face uses the same unit intervals in $x$ and $\tau$. These eight sites remain distinct modulo four.

Fix the two marked and six exterior classes individually. Let $T(ab,cd)$ be the integral with leg classes $a,b$ and cap classes $c,d$, divided by the **intact** partition function. Global complex conjugation of every link preserves Haar measure and sends the integrand to its complex conjugate, so this integral is real. It also gives equality after simultaneous dualization of all labels, including exterior labels.

For the $x$ reflection, cut through both bond planes at $1/2$ and $L/2+1/2$. The endpoints of all cut bonds are pairwise disjoint. In particular, at $L=4$ the two seams use layers $(0,1)$ and $(2,3)$. Condition on the cut link variables and use a gauge transformation at one endpoint of each to set them to identity. The remaining integrations retain product Haar measure. A crossing face now has kernel, up to interchange of the two sides,

$$
\chi_\rho(UV^{-1})=\sum_{m,n}\rho_{mn}(U)\overline{\rho_{mn}(V)} .
$$

Reversing its orientation gives the dual kernel, which is equally positive. Products and nonnegative sums preserve this property. In particular, a crossing weight need not be real or pointwise nonnegative.

All eight fixed parallel faces and both caps cross the first $x$ seam. Their respective labels need no matching condition. The two leg faces lie in the opposite interiors. Reflection reverses the boundary convention, so complex conjugation of the reflected half-function pairs the **same** signed label. Integrating a linear combination of such half-functions against the positive crossing kernel proves $[T(ab,cd)]_{a,b}\succeq0$ at fixed $c,d$. Starting again from the original integral and reflecting in $\tau$ proves $[T(ab,cd)]_{c,d}\succeq0$ at fixed $a,b$. Nonnegative combinations of crossing labels remain valid. This argument does not license arbitrary additional conditions on the exterior transverse legs.

Reflection in $x$ or $\tau$ followed by charge conjugation exchanges just the corresponding interior pair. Interchanging $x$ and $\tau$ reverses orientation on every fixed parallel face and transports the boundary orientation to its negative. Charge conjugation restores every label, giving $T(ab,cd)=T(cd,ab)$ up to the permitted within-pair exchanges. Reflection in $r$ with conjugation exchanges marked sides and their corresponding triples. This last symmetry permutes the conditioning data.

Summing over the individual assignments in each histogram preserves the two positive forms and the exchanges. Thus

$$
M_{ab}=T(ab,**),\qquad M\succeq0
$$

holds for all $4^2\binom{6}{3}^2=6{,}400$ ordered choices. Neither a mark nor a conditioning event has been divided out. An event of zero mass therefore causes no exception. The entries of $M$ are also nonnegative from the transfer interpretation in section 3. Individual entries of $T$ with neither pair equal need not have this sign.

## 2. Split caps and their multiplicities

Partition activity into any disjoint classes indexed by $i$, for instance $F=\{+,-\}$ and $H$. Keep the conditioning fixed. Define

$$
\begin{aligned}
p&=T(00,**),& S_i&=T(0i,**),& O_{ij}&=T(ij,**),& O&=\sum_{i,j}O_{ij},\\
x_i&=T(0i,00),& c_i&=T(0i,0A),& b_i&=T(0i,AA),\\
D_i&=T(00,i*),& z_i&=T(00,iA),& b&=\sum_i b_i,& z&=\sum_i z_i .
\end{aligned}
$$

Every $S_i$ refers to **one specified leg** and $D_i$ to **one specified cap**. By the exchange symmetries,

$$
S_i=x_i+2c_i+b_i,\qquad D_i=x_i+z_i .
$$

The equal-pair diagonals in section 1 give $x_i,b_i,z_i\ge0$. Also $\sum_i D_i\le p$ by expanding the first cap. At fixed legs $0i$, collapse the cap matrix to $0,A$. Its determinant gives $c_i^2\le x_i b_i$, even if $c_i$ is negative. At fixed legs $AA$, the analogous matrix has upper triangle $(z,b,O-z-2b)$. Consequently,

$$
S_i\le(\sqrt{x_i}+\sqrt{b_i})^2,\qquad
b+z\le\sqrt{zO}.
$$

For gains $g_i\ge0$, let $g=\min_i g_i$ and choose $R>0$. Weighted Cauchy gives $g_i x_i+R b_i\ge g_iR S_i/(g_i+R)$. Adding over $i$ and using $Rb-gz\le R\sqrt{zO}-(R+g)z$ proves

$$
G=\sum_i g_iD_i\ \ge\
\sum_i\frac{g_iR}{g_i+R}S_i-\frac{R^2}{4(g+R)}O .
\tag{1}
$$

This also covers $g=0$. The $O$ is total activity. Restricting it to $H$ alone would discard allowed mixed terms. Section 5 gives one justified way to use $O_{HH}$.

Summation over ordered histograms removes all exterior replacements by linearity. The resulting $D_i$ is the corresponding unconditioned signed cube integral with both leg labels zero and one specified cap in class $i$. Counting the reflected cap again would double the mass.

## 3. Projected trials and the direction of the inserted trace

Use $X,Y$ for the spatial link configurations at times zero and one. Orient the four spatial sides cyclically as $e,a,c,b$, starting along $+x$ at $r=0$. Let $K$ be product convolution, with one oriented link kernel $v(X_eY_e^{-1})$. Write $P$ for the spatial gauge average, $W$ for multiplication by the spatial Wilson weights, and

$$
H_0=P W^{1/2}(W^{1/2}KW^{1/2})^{L-1}W^{1/2}P,\qquad
Z=\operatorname{Tr}(H_0 K).
$$

Integrating the temporal links implements the gauge average at each step. It commutes with $K,W$ and all link representation projectors, so the averages collapse to the two endpoint projections displayed here. Both $K$ and $H_0$ are positive. The eigenvalue of $K$ on a product of identified link representations is the product of the respective $\lambda$'s. These convolution operators on the finite lattice are trace class, by the finite dimension sum in section 1.

Let $E$ project onto the two exact mark representations $i,j$, both legs vacant, and the specified exterior event. A projected one-link kernel is $d_\rho\lambda_\rho\chi_\rho(X_eY_e^{-1})$. Consequently

$$
B=H_0^{1/2}K^{1/2}/\sqrt Z,\qquad
p=\|BE\|_{\mathrm{HS}}^2 .
$$

The same identity applies to any event of labels on the temporal cut, giving the earlier entrywise sign of $M$. Histogram events are sums of orthogonal assignment projectors.

For **positive output legs**, use the multiplication operator

$$
N(Y)=\overline{\operatorname{Tr}(Y_eY_aY_cY_b)}
$$

on the right in $\operatorname{Tr}(H_0 K E N)$. Here the upper cap has positive boundary orientation. The adjoint $N^*$ multiplies by the positive trace, which maps the source to outputs $I\subset 3\otimes i$, $J\subset3\otimes j$, with both legs $+$. This distinction between the trace in the pairing and its adjoint matters for gains that distinguish the two fundamental signs.

Let $Q_{IJ}$ be these output projectors with the same exterior condition, and $P_{IJ}=\|B Q_{IJ}\|_{\mathrm{HS}}^2$. Write $t=\lambda_3=\lambda_{\bar3}$. The finite sum

$$
Y_0=\sum_{I,J}\sqrt{\frac{\lambda_i\lambda_j}{\lambda_I\lambda_J t^2}}\,
B E N Q_{IJ}
$$

satisfies $\langle B,Y_0\rangle_{\mathrm{HS}}=\operatorname{Tr}(H_0 K E N)/Z$. To see this, move the rightmost $K^{1/2}$ around the trace in each term. The displayed ratio converts the output eigenvalue to the source eigenvalue on the four changed links. All other factors commute through the insertion. Finally, $EN=EN\sum_{I,J}Q_{IJ}$. This avoids an unbounded global inverse of $K$.

For the norm, expand $N^*$ in the four fundamental matrix entries of the cyclic trace. Each of the two initially empty legs gives a factor $1/3$ by Haar orthogonality and identifies the adjacent indices in the two copies. The remaining sum on the first mark is

$$
\sum_{u,v}P_i\,M_{\overline{U_{uv}}}\,P_I\,M_{U_{uv}}\,P_i
=\frac{d_I}{d_i}P_i .
$$

Here $M_f$ is multiplication by $f$ and $P_i$ projects onto the matrix coefficients of $i$. The sum intertwines both left and right translations, hence is scalar on this block. In the orthonormal basis $\sqrt{d_i}\,i_{\alpha\beta}$, its trace is $(d_i/d_I)d_I^2=d_i d_I$. Each Clebsch–Gordan isometry contributes a squared sum $d_I$, once on each matrix index, and $3\otimes i$ is multiplicity free. Division by the block dimension $d_i^2$ proves the identity. The second mark gives the same calculation with $j,J$.

Thus with $w_{iI}=d_I\lambda_i/(3d_i\lambda_I)$,

$$
\|Y_0 Q_{IJ}\|_{\mathrm{HS}}^2
=\frac{p}{t^2}w_{iI}w_{jJ}.
$$

A coefficient ratio of at least $3t(1+g_s)$ on each active cap class $s$, with vacuum ratio $3t$, implies $\operatorname{Tr}(H_0 K E N)/Z\ge3t(p+G)$. Indeed the residual is a positive crossing kernel for the $x$ cut and both interior legs are vacant. Pairing with each output separately now yields

$$
3t^2(p+G)\ \le\ \sum_{I,J}\sqrt{p\,w_{iI}w_{jJ}P_{IJ}} .
\tag{2}
$$

For the opposite trace one can conjugate **both** mark labels and **both** exterior histograms in the positive-output formula. For paired gains, use the mean insertion on the left and the arithmetic mean of the two sums on the right. One may enlarge a target event to a coarser output bin after computing its exact weight.

When $i=j=0$, both weights are $1/t$. For one sign, (2) gives

$$
P_{33}\ge9t^6\big[(2\ell-\ell^2)p+2\ell G\big],
\qquad 0\le\ell\le2.
$$

This follows from the nonnegative square $(p+G-\ell p)^2$ when $p>0$. If $p=0$ then $G=0$. Concavity of the square root gives the same bound on the average target for paired gains. In a linearized comparison, lower the positive prefactor against the true nonnegative source **before** replacing $G$ by a potentially negative support.

## 4. Independent coefficient check at six

The accompanying standard-library script computes multiplicities of $(3\oplus\bar3)^{\otimes n}$ by tensoring one step at a time. For $A_\rho=[\chi_\rho]e^{\chi_3+\chi_{\bar3}}$, the Taylor sum through $N=60$ has absolute tail at most

$$
\frac{6^{N+1}}{(N+1)!}\frac{1}{1-6/(N+2)} .
$$

All comparisons use integer or rational arithmetic. The mean plaquette of a single face is $t=A_3/(3A_0)$. For the trace $N$ in section 3, the coefficient ratio on cap $\rho$ equals $\sum_{\sigma\subset3\otimes\rho} A_\sigma/A_\rho$ by character orthogonality. Averaging it with the dual ratio gives the paired test.

The table gives strict lower bounds for the ratio divided by $3t$, minus one. These refinements can be used with any available corresponding cap or leg partition.

| Upper cap class | Positive output legs | Mean of the two signs |
|---|---:|---:|
| $3$ | .2965948 | .3634087 |
| $\bar3$ | .4302226 | .3634087 |
| $6$ | .5943384 | .7603161 |
| $\bar6$ | .9262937 | .7603161 |
| $8$ | .7063459 | .7063459 |
| Degree at least three | .8833221 | 1.0873686 |

For the infinite remainder let $k$ count factors of the inserted sign and $l$ its opposite in the mixed tensor series. Multiplication by the inserted character weights each summand by $k$. In Dynkin degree at least twelve, $k+l\ge12$. For the directed threshold $C=3t(1+.8833221)$ only $k=0,1,2$ can have a deficit. Replace $(k,l)$ by $(k+4,l-2)$. Two copies of the opposite sign embed into four copies of the inserted sign, so multiplicity cannot decrease. The three image sets are disjoint and outside the deficit sets. The script verifies with an upper bound on $C$ that

$$
\frac{(12-k)(11-k)(k+4-C)}
{(k+1)(k+2)(k+3)(k+4)}>C-k
$$

in each case. For the paired threshold the weight is $(k+l)/2\ge6$. This proves the stated tail bounds and in particular validates the original coarser gains.

## 5. Two stronger supports on the same data

Write $g=g_F\le h=g_H$. Both refinements apply even when the two marks are occupied. They use only $p,S_F,S_H,O,O_{HH}$ already available in the conditioned leg matrix.

**Retain part of the $00$ determinant.** Its cap matrix on $*,H$ gives $D_H^2\le p\,T(00,HH)\le pz_H$. For any $\epsilon>0$,

$$
\begin{aligned}
hD_H
&=(h+\epsilon)x_H+g z_H+(h+\epsilon-g)z_H-\epsilon D_H\\
&\ge (h+\epsilon)x_H+g z_H
-\frac{\epsilon^2p}{4(h+\epsilon-g)} .
\end{aligned}
$$

Thus one can raise $h$ to $h+\epsilon$ in the $S_H$ coefficient of (1) at the displayed cost. The denominator on $O$ stays unchanged. For $h>g$, $S_H>0$ and fixed $R>0$, the improvement has positive first derivative at $\epsilon=0$, while the cost has derivative zero.

**Allow an extra rate on the higher class.** The $AA$ slice gives $b_H^2\le z\,T(HH,AA)\le zO_{HH}$. The last step uses the nonnegative entries $T(HH,00)$ and $T(HH,0A)$. For $\Delta\ge0$,

$$
Rb+\Delta b_H\le\sqrt z\,(R\sqrt O+\Delta\sqrt{O_{HH}})-Rz .
$$

Use rate $R$ for $F$ and $R+\Delta$ for $H$ in the first weighted Cauchy inequality. Completing the square in $\sqrt z$ gives the **combined bound**

$$
\boxed{\begin{aligned}
G\ \ge\ 
&\frac{gR}{g+R} S_F+
\frac{(h+\epsilon)(R+\Delta)}{h+\epsilon+R+\Delta}S_H\\
&-\frac{\epsilon^2 p}{4(h+\epsilon-g)}
-\frac{(R\sqrt O+\Delta\sqrt{O_{HH}})^2}{4(g+R)} .
\end{aligned}}
\tag{3}
$$

At $\epsilon=0$ take the corresponding loss to be zero. A linear support replaces the last squared numerator by $(1+s)R^2 O+(1+1/s)\Delta^2 O_{HH}$ for any $s>0$. For $\Delta=0$ use $R^2O$ directly.

To see strict improvement over the scalar family in isolation, take a homogeneous table on $0,F,H$ given by $T(ab,cd)=u_a u_b u_c u_d/4$, $u=(1,1-v,v)$, $0\le v\le1$. Its slices are positive, $p=O=1$, $S_H=v$ and $O_{HH}=v^2$. One may divide all entries by four for total mass one. These are algebraic examples with no claim of physical realization.

- At $g=0,h=1,v=1$, (1) has maximum $1/4$ over all $R>0$. Taking $R=1,\epsilon=1,\Delta=0$ in (3) gives $7/24$.
- At $g=0,h=1,v=1/10$, (1) has supremum zero. Taking $R=1/200,\Delta=9R,\epsilon=0$ in (3) gives $419/1680000>0$.

## 6. General signed partition

The same two ideas can be applied to any finite partition, including separate signs. Put $\mathcal O=[O_{ij}]$, $Z_0=[T(00,ij)]$, $B_0=[T(AA,ij)]$, and $\mathbf b=(b_i)$. Then

$$
\begin{pmatrix}p&D^\top\\D& Z_0\end{pmatrix}\succeq0,\qquad
\begin{pmatrix}z&\mathbf b^\top\\\mathbf b&B_0\end{pmatrix}\succeq0,
\qquad B_0\preceq\mathcal O .
$$

For the last relation use $\mathcal O-B_0=Z_0+2[T(0A,ij)]\succeq0$. The matrix $Z_0$ is also entrywise nonnegative, with row sums $z_i$.

Choose nonnegative parameters $\alpha_i,R_i,R,\eta$, with $R_i>0$. Choose $m\le\min_i\alpha_i$ with $R+m>0$, and require

$$
(\alpha_i-g_i)^2\le4\eta(\alpha_i-m)\quad\text{for every }i .
$$

Write $d_i=\alpha_i-g_i$, $q_i=R_i-R$. The first block gives

$$
(d^\top D)^2\le p\,d^\top Z_0 d
\le p\sum_i d_i^2 z_i
\le 4p\eta\sum_i(\alpha_i-m)z_i .
$$

Here the middle inequality follows from $2d_i d_j\le d_i^2+d_j^2$ and entrywise positivity. Therefore $G\ge\sum_i\alpha_i x_i+m z-\eta p$. The second block gives $q^\top\mathbf b\le\sqrt{z\,q^\top\mathcal O q}$, even if some $q_i$ are negative. Combining this with the bound on $b+z$ yields

$$
G\ge
\sum_i\frac{\alpha_iR_i}{\alpha_i+R_i} S_i-\eta p
-\frac{(R\sqrt O+\sqrt{q^\top\mathcal O q})^2}{4(R+m)} .
\tag{4}
$$

For rational parameters, replacing the squared numerator as in section 5 gives a rational linear inequality. All quantities on its right are obtained from the original leg matrix. Neither (3) nor (4) requires storing a conditional six-face tensor.

## Reproduction

Run the following command in this directory with Python 3 and assertions enabled.

~~~sh
python3 -B check.py
~~~

The script checks the orientation generators, the small periodic coordinate cases, tensor dimension identities, the coefficient inequalities and the two exact examples. Its transcript is in check.txt. The reflection, transfer and determinant arguments above are mathematical derivations.
