# Cube reflection and the sharper scalar bound

**Verdict.** The cube estimate on page 2 of `next.tex` is valid for every even side length $L\ge4$. Both interfaces are needed. The proof uses separate reflections in different coordinate directions, each applied to the original integral. A stronger family of linear inequalities follows from a determinant that was left unused. Keeping all six binary reflection matrices gives the short-proof bounds

$$
q>0.20454518,\qquad u_L(6)>0.453940007728 .
$$

Here $q$ is the active probability on a specified transfer link. These are bounds for the small set of tests described below. They do not decide the full target or estimate an optimum of the larger program.

## 1. Geometry and gauge fixing

Let $h_0(U)=\Re\operatorname{tr}(U)/3$, $C=\int \exp(\beta h_0)\,dU$ with Haar probability, $v=\exp(\beta h_0)/C$, $V=1$ and $A=v-1$. Each unoriented elementary plaquette occurs once. For each specified pattern of replacements use the partition integral divided by the unmodified partition integral. Replacing a factor by $V$ removes the whole factor. Replacing it by $A$ does not insert a pointwise nonnegative function.

Translate a unit cube to coordinates $0,1$ in its three axes. To exchange its two faces normal to a chosen axis $t$, write $L=2n$ and reflect $x_t\mapsto1-x_t$ modulo $L$. The plus sites have coordinates $1,\ldots,n$ and the minus sites $0,-1,\ldots,1-n$. The crossing bonds are precisely the positive $t$ bonds starting at $0$ and $n$. There are $2L^3$ such bonds and $4L^3$ distinct endpoints. At $L=4$ the plus slices are $1,2$ and the minus slices are $0,3$. The two interfaces use all sites without sharing an endpoint.

Condition on the crossing transporters. For the gauge rule $U_{xy}\mapsto g_x U_{xy} g_y^{-1}$ set $g_y=U_{xy}$ at the plus endpoint of a near bond $0\to1$ and $g_x=U_{xy}^{-1}$ at the plus endpoint of a far bond $n\to n+1$. Use identity at every other site. All crossing transporters become identity. The other links undergo fixed left and right translations conditional on the crossing transporters, so their product Haar measure is preserved. Each plaquette factor is a class function, hence the integral is unchanged. The remaining crossing-link integrals contribute one.

For one fixed direction, every crossing plaquette pairs a plus transverse link $U$ with its mirror $W$. The resulting trace is that of $UW^{-1}$ or its inverse according to the orientation and the interface. The four cube faces parallel to $t$ are near crossing kernels. The other two faces are interior mirror partners. No face of this cube reaches the far interface. All far factors are intact. At a different choice of $t$ the crossing sets can intersect even in entire plaquette cycles. The gauge change above is made afresh for each inequality. No simultaneous fixing of different directions is used.

At $\beta=6$ the numerator of $v$ is the exponential of $\chi_3+\chi_{\bar3}$. Its character coefficients are nonnegative by tensor-product multiplicities. Division by $C$ makes the trivial coefficient one, so $V,A,v$ all have nonnegative character coefficients. For an irreducible unitary representation $R$,

$$
\chi_R(UW^{-1})=\sum_{i,j}R(U)_{ij}\overline{R(W)_{ij}}.
$$

Thus each crossing factor is a positive semidefinite kernel, including an inverse orientation, which replaces $R$ by $\bar R$. Their product is again a positive semidefinite kernel on all interior configurations by multiplying the matrix-element features. Integrating against two mirrored interior factors gives a Gram form. This argument applies to arbitrary real linear combinations of $V,A$ on the two mirrored faces. The linear combination itself need not have nonnegative coefficients.

## 2. All binary patterns

Let $T_{ijk}$ denote the normalized integral with $i,j,k$ active faces on the three opposite pairs and all remaining faces of the cube vacant. Each count refers to one specified arrangement. Coordinate permutations and reflections about the cube center give symmetry in the three counts and exchange the two faces of any pair. Write

| Sorted counts | 000 | 001 | 002 | 011 | 012 | 022 | 111 | 112 | 122 | 222 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Entry | $r$ | $x$ | $z$ | $c$ | $b$ | $d$ | $e$ | $g$ | $h$ | $j$ |

Here $c$ is the draft's $c_1$. For fixed crossing pair counts $i,j$ use the Gram form on the remaining face pair. This gives the six matrices

$$
M_{00}=\begin{pmatrix}r&x\\x&z\end{pmatrix},\quad
M_{01}=\begin{pmatrix}x&c\\c&b\end{pmatrix},\quad
M_{02}=\begin{pmatrix}z&b\\b&d\end{pmatrix},
$$

$$
M_{11}=\begin{pmatrix}c&e\\e&g\end{pmatrix},\quad
M_{12}=\begin{pmatrix}b&g\\g&h\end{pmatrix},\quad
M_{22}=\begin{pmatrix}d&h\\h&j\end{pmatrix}
\quad\succeq0\ \text{each}.
$$

Every coordinate except $e$ appears on some diagonal. **The entry $e=T_{111}$ must be allowed to have either sign** when using only these inequalities.

Leave the two caps unchanged and consider the four other faces. Write $p,S,O,J,B,F$ for one specified arrangement of zero, one, two opposite, two adjacent, three, or four active sides. Write $D$ for four vacant sides with a specified active cap and the other cap unchanged. Expansion of the caps gives

$$
\begin{aligned}
p&=r+2x+z,& S&=x+2c+b,& O&=z+2b+d,\\
J&=c+2e+g,& B&=b+2g+h,& F&=d+2h+j,\\
D&=x+z,& N&=p+4S+2O+4J+4B+F=1,&
q&=S+O+2J+3B+F.
\end{aligned}
$$

In particular $S=s/4$, $O=o/2$, $J=a/4$, $B=h_3/4$, $F=f$ in the draft. Each four-face entry is the all-ones quadratic form in the corresponding matrix, so all six are nonnegative. Also $0\le D\le p$.

## 3. Independent proof of the proposed bound

The first three determinants say

$$
pz\ge D^2,\qquad xb\ge c^2,\qquad zO\ge (z+b)^2.
$$

Using $D=x+z$ gives a useful identity

$$
xz\bigl(DO-(S-D)^2\bigr)
=xD(zd-b^2)+4zD(xb-c^2)+\bigl(x(b-z)-2zc\bigr)^2 .
$$

Hence $(S-D)^2\le DO$ for $xz>0$. If $z=0$ then $x=b=c=0$. If $x=0$ then $c=0$, $D=z$, $S=b$ and $(b-z)^2\le(b+z)^2\le zO$. This proves both sides

$$
\left(\sqrt{S+O/4}-\sqrt{O/4}\right)^2
\le D\le
\left(\sqrt{S+O/4}+\sqrt{O/4}\right)^2.
$$

The draft's separate weighted Cauchy and square-completion proof of the lower bound is correct, including limits when $S$ or $O$ vanishes.

The other cap inequality on page 4 is already implied by these three matrices. Set $G_0=M_{00}+M_{01}$ and $G_1=M_{01}+M_{02}$. The squared norms of $(1,0)$ in these two forms are $p-D,D$. The squared norms of $(1,1)$ are $p+S,S+O$. The two cross terms sum to $p+S$. Cauchy–Schwarz in each form gives

$$
p+S\le\sqrt{(p-D)(p+S)}+\sqrt{D(S+O)}.
$$

Applying Young's inequality yields every draft row $R$. This also checks the vacancy counts independently of the transfer factorization.

## 4. A stronger projection on the same coordinates

For $0<k<1$, $0\le\lambda<1/(1-k)$ and $u\ge0$,

$$
\boxed{\displaystyle
(1-2\lambda u)D\ge kS-\lambda u^2p-
 \frac{k^2O}{4(1-k)(1-\lambda(1-k))}.}
$$

Take $2\lambda u<1$ when using this to bound $D$ from below. To prove it, first use $c\le\sqrt{xb}$ and $b\le\sqrt{zO}-z$ to get

$$
 kS\le x+\frac{k}{1-k}b
 \le D+\frac{k\sqrt{zO}-z}{1-k}.
$$

Retain $-\lambda z$ and complete the remaining square in $\sqrt z$. Finally use $z\ge2uD-u^2p$ from $pz\ge D^2$. Setting $\lambda=0$ recovers the draft's linear inequality. Another useful row follows from $b\le B$ in the first step,

$$
(1-2u)D\ge kS-u^2p-\frac{k}{1-k}B.
$$

For a strict separation take $(p,s,o,a,h_3,f,D)=(.436,.438,.075,0,0,.051,.062)$. This has $q=.198$ and satisfies $S^2\le pO$, the entire draft families $C,R$, and both ordinary trial inequalities for every scale. At $k=.7,\lambda=1,u=.14$ the first boxed linear inequality has residual $-.0015894$. These are algebraic test coordinates. No Wilson realization is claimed.

### Sharp bound from the first three matrices

Let $m=\sqrt{pO}$ and $D_0=(\sqrt{S+O/4}-\sqrt{O/4})^2$. The matrix $M_{00}+2M_{01}+M_{02}$ has entries $p,S,O$ and implies $S\le m$. For nonnegative given $p,S,O$ satisfying this condition, the smallest achievable $D$ under the first three matrices and entry signs is

$$
D_{\min}=
\begin{cases}
D_0 & m-S\ge D_0,\\[3pt]
\displaystyle\frac{pS}{p+m+2\sqrt{p(m-S)}} & m-S<D_0 .
\end{cases}
$$

For $S=0$ use $r=p,d=O$ and set the other four entries to zero. Otherwise $p,O>0$. Write $y=\sqrt z$. Then

$$
D/\sqrt p\le y\le\min(\sqrt D,\sqrt O),\qquad
\sqrt S\le\sqrt{D-y^2}+\sqrt{y\sqrt O-y^2}.
$$

The sum on the right is concave in $y$ and has its unconstrained maximum at $y_*=\sqrt{DO}/(2\sqrt D+\sqrt O)$, as direct differentiation verifies. At $D=D_0$ this maximum equals $\sqrt S$ and $y_*\ge D_0/\sqrt p$ exactly when $m\ge S+D_0$. This proves the first case once attainability is checked below.

In the second case $m<2D_0+\sqrt{D_0O}\le 2D+\sqrt{DO}$, so $y_*<D/\sqrt p$. The constrained maximum is at $D/\sqrt p$. Consequently

$$
S\le \frac Dp\bigl(\sqrt{p-D}+\sqrt{m-D}\bigr)^2
=m-\frac{(\sqrt{(p-D)(m-D)}-D)^2}{p}.
$$

Move the square to the other side, take square roots and use $\sqrt{(p-D)(m-D)}\le D+\sqrt{p(m-S)}$. Squaring this last inequality gives the second floor. At that floor $D\le pm/(p+m)$ and the last relation holds with equality.

In either case choose $D$ equal to its floor and $y=y_*$ or $D/\sqrt p$ as appropriate. Take

$$
 z=y^2,\quad x=D-z,\quad r=p-2D+z,\quad
 b=y(\sqrt O-y),\quad d=(\sqrt O-y)^2,\quad c=\sqrt{xb}.
$$

These entries are nonnegative, the first determinant is $pz-D^2\ge0$ and the next two are zero. They attain the stated $S,O,p,D$. Sharpness here concerns only the first three matrices.

## 5. Exact six-matrix scalar certificate

Use the analytic square and four-trial inequalities from the draft. With $t=(\log C)'$, $\delta=t'/t$, $\rho=\delta/t$, $w=18t^6$ and $0\le l\le2$, put

$$
 G(l)=w((2l-l^2)p+2l\rho D).
$$

The inputs are $F\ge G(l)$, $q\ge4G(l)-12wl^2B$ and $u_L(6)\ge t+\delta q$. The factor 12 in the second inequality counts the ordered distinct pairs of squares through one spatial link. The two trial scales can be selected separately. The certificate verifier checks the arithmetic assuming these trial bounds. Their Hilbert-space proof is independent of the cube projection.

The verification uses exact rational coefficients. For the gains replace $w,\rho$ by $.102430320502,.363408767955$ and for the loss replace $w$ by $.102430320503$. Subtract from $q-.20454518 N$ the square row at $l=1.054412546709$ with multiplier $.363861510740$ and the four-trial row at $l=1.011849253454$ with multiplier $.431593308247$. Next subtract $a(v,1)M(v,1)^\mathsf T$ for each row in the following table.

| Matrix | $a$ | $v$ |
| --- | ---: | ---: |
| $M_{00}$ | .303640042231 | −.176163694278 |
| $M_{01}$ | .510044648792 | −.260695784710 |
| $M_{02}$ | .159316329726 | −.385779323634 |
| $M_{11}$ | 1.194185699252 | .266820026107 |
| $M_{12}$ | .343893944297 | −.272998629839 |

The last matrix $M_{22}$ contributes its diagonal signs. If $\gamma$ is the residual coefficient on $e$, extract $(\gamma/2)(c+2e+g)$. The verifier checks that $\gamma/2$ and every remaining coefficient on the nine unsigned entries exceed $10^{-9}$ in the printed calculation. At least one unsigned entry is positive because $e^2\le cg$ and $N=1$. Thus the inequality on $q$ is strict.

### Independent character check

On $\operatorname{diag}(X,Y,(XY)^{-1})$ put $P=X+Y+(XY)^{-1}+X^{-1}+Y^{-1}+XY$ and let $\Delta$ be the Weyl alternant with exponents $(2,1,0)$. In $\Delta P^n$ the coefficient of $X^{a+b+2}Y^{b+1}$ is the multiplicity $m_{a,b}(n)$ in $(3\oplus\bar3)^{\otimes n}$. Indeed the Weyl numerator of highest weight $(a,b)$ has just that monomial in the strictly dominant chamber $i>j>0$. This computes the multiplicities directly in Laurent arithmetic. In particular $m_{a,b}(n)=0$ for $a+b>n$ by the largest possible $X$ exponent.

Set $A_R=\sum_n m_R(n)/n!$ and $\nu_R=\sum_n n m_R(n)/n!\,/A_R$. At six one has $t=A_3/(3A_0)$, $\delta=(\nu_3-\nu_0)/6$ and $\lambda'_R/\lambda_R=(\nu_R-\nu_0)/6$. Use $m_R(n)\le6^n$, truncate at order 55 and bound the two tails by geometric series with ratios $6/57$ and $6/56$. Explicit degrees two through five and $\nu_R\ge6$ thereafter give

$$
t>0.42253173964998,\quad \delta>0.15355173892809,\quad
\lambda'_R/\lambda_R>0.29845358389722\quad(a+b\ge2).
$$

This provides a stronger cap derivative row when fundamental and higher labels are separated.

## 6. More than two face labels

For the three labels $V,F_1,H$ use $F_1=3t(\chi_3+\chi_{\bar3})$ and $H=v-V-F_1$. All are real, invariant under inversion and have nonnegative character coefficients. A fixed assignment of four crossing labels leaves a $3\times3$ Gram matrix on the two interior faces, including when that pair is the cap pair. Sum the unspecified pair over ordered labels, so every unequal pair has multiplicity two. Each side marginal is a nonnegative all-ones quadratic form. The cap responses $D_{F_1}$ and $D_H$ are nonnegative by using a permanently vacant pair as interior partners. For a cap insertion $W$ of $h_0v$ with four vacant sides one has

$$
W\ge tp+\delta D_{F_1}+0.29845358389722\,D_H.
$$

The crossing kernel for the difference has nonnegative character coefficients by the preceding derivative computation. The verifier also checks the relative bound $\lambda'_R/\lambda_R>1.9436\,\delta$ on higher labels.

For separate conjugate sectors choose the **outward orientations of all faces from one oriented three-cube**. Reflection reverses the induced orientation between the two interior partners. Hence the lower partner of label $R$ pulls back to the complex conjugate of the upper partner with the same label. This produces a Hermitian Gram matrix indexed by matching labels. Each crossing label becomes either $\chi_R$ or $\chi_{\bar R}$, both positive semidefinite kernels. Global link conjugation $U\mapsto\bar U$ preserves the unmodified action, makes each assigned integral real and exchanges all signs simultaneously. An orientation-reversing cube symmetry flips all outward orientations together, so global conjugation restores the label convention. In particular one may use unordered opposite pairs and permute the pairs. Along the lower edge of each side, the outward orientation follows the cyclic order of the upper cap translated down. All side labels therefore match the cyclic transfer convention up to one simultaneous conjugation, depending on which argument of the kernel comes first.

| Label choice | Coordinates | Matrices | Order | Entries without a diagonal sign |
| --- | ---: | ---: | ---: | ---: |
| $0,A$ | 10 | 6 | 2 | 1 |
| $0,F_1,H$ | 56 | 21 | 3 | 10 |
| $0,+,-,H$ | 126 | 34 | 4 | 32 |
| $0,+,-,6,\bar6,8,\mathrm{tail}$ | 2,130 | 226 | 7 | 923 |

The last two rows quotient by simultaneous conjugation. A coordinate with no identical-label opposite pair need not be given a sign constraint. All the normalized coordinates lie in $[-1,1]$. For a diagonal entry, retain its identical-label pair and a second pair and sum over the third. Every summand is nonnegative because the identical-label pair was retained. The resulting four-side probability is at most one. For an off-diagonal entry apply a $2\times2$ principal minor. These cube matrices use different variables from the positional wing matrices.

### Conditioning the stronger linear row

Suppose the vacant pair is parallel to axes $x,t$ and the exterior data are labels on other parallel $x,t$ plaquettes with the same $x,t$ intervals, translated only in the remaining coordinates. In particular one may prescribe two ordered histograms of three exterior parallel links each on the transfer cut. Work with unnormalized joint masses. Each exterior plaquette is crossing for both reflections normal to $x$ and $t$. The exchange of these axes, or a flip of either coordinate about its midpoint, reverses every exterior orientation simultaneously. Global complex conjugation restores the exterior assignment while preserving the vacancy and binary activity factors. Thus the first three matrices of Section 2 remain valid for each exterior assignment and for sums defining the histograms. The two histograms can differ.

In this conditional setting $c$ may have either sign because a reflection normal to the vacant pair could exchange the two histograms. The first linear row of Section 4 only uses $c^2\le xb$ and the other two determinants. One may select different $k,\lambda,u$ in each class, divide by $1-2\lambda u>0$ and sum to get a single lower bound on $D$. The row using $B$ would require additional justification under conditioning.

## Reproduction

Run in this directory with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B geometry_checks.py
python3 -B cube_certificate.py
~~~

The first script checks all plaquette positions and four reflection axes on $L=4,6,8$ using exact noncommuting determinant-one monomial matrices with complex traces. It checks gauge changes, both interface orientations, intersections of crossing sets, every oriented cube symmetry, marginal multiplicities, algebraic identities, two sharp cases and strict separation. The second script computes independent character enclosures and verifies the residual with rational arithmetic. Neither script reads the earlier bundle or requires an optimizer. The finite checks exercise the construction, while the argument in Sections 1 and 2 establishes positivity for all allowed sizes.

