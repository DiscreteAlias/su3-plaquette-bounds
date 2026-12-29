# Three spatial groups in one four-wing tensor

This proof uses the same isotropic Wilson measure, transfer slab, reflection argument and spectral lower bounds as the two-end mean insertion in leap30 and the ordered-arm conditions in live31. It concerns even periodic hypercubes of side at least four at coupling 32/5. Its conclusions are conditional on those analytic hypotheses. All tests below are linear in the original probabilities.

## Measured quantities

Use four-bit masks. Take the active wing to be bit 1. Fix an opposite mask $d$ with $d\mathbin{\&}1=0$, and take the central edge vacant. Let $W_{ab}=W_0(d,a,b)$ be the full ordered temporal arm matrix, with the usual orbit normalization. Let $x$ be nonnegative, supported on even indices. Write $e$ for the all-ones vector. Our available output is

$$
 U(x)=\sum_{a,b\ {\rm even}} x_a x_b W_1(d+1,a+1,b+1).
$$

The weights restrict the input to a vacant active square. They still resolve the other three temporal arms on each side.

## The common tensor

Let $A_{ab;sl}$ denote the real simultaneous expansion of the four temporal and four spatial labels on each side, with binary vacuum and occupied bins. The fixed parallel marks include the central vacuum and the entire mask $d$. For each $s,l$, the matrix in $a,b$ is positive semidefinite by axial reflection. Indeed every fixed spatial face on the reflection plane gives a positive character kernel and the labels on each half are conjugate under reflection. The expansions of multiple spatial faces may share edges. The product of their positive kernels is still positive. Exchanging space and time, and reversing orientations by reflection and conjugation as needed, gives $A_{ab;sl}=A_{sl;ab}$. This step uses the same four-wing resolution on each pair of indices. The arm marginal is $\sum_{s,l} A_{ab;sl}=W_{ab}$.

Let $k(s,l)=(s\bmod2)+(l\bmod2)$ and $C_j=\sum_{k(s,l)=j} A_{\cdot\cdot;sl}$. Then
$$
 C_j\succeq0,\qquad \sum_{j=0}^2 C_j=W,\qquad
 e^\top C_j e=S_j:=\sum_{k(a,b)=j}W_{ab}.
$$
The last equality is the space-time interchange. In particular a test vector on the other three temporal arms and a sum over all temporal arms constrain the same three matrices. No entrywise positivity of the full tensor is assumed.

## Insertion and projection

Let $T$ and $T'$ denote the positive lower endpoints for $t$ and $t'$ from rotate29. Put $H=18T^6$, $g=T'/T^2$ and $(f_0,f_1,f_2)=(0,1,2+g)$. Then
$$
 U(x)\ \ge\ H\sum_{j=0}^2 (1+g f_j)x^\top C_jx .
$$

For the proof, at each fixed pair of spectator masks consider the vacuum square source of the mean two-end insertion. Its two cyclic signs have orthogonal ranges in the output event, since the active square has all four labels in the same fundamental sign. The mean operator $V$ has squared norm $1/(2t^2)$ on that source. This follows either from the vacuum case of leap30 or from applying the averaged trace to the unit vacuum, multiplying by $t/t^2$ for the transfer ratio, and using orthogonality of the two unit character states. Thus the event probability pays at least $2t^2$ times the expectation of $VV^*$. Each spectator projection commutes with the active operator. Summing these estimates with $x_a x_b\ge0$ retains their direction.

In the resulting two-end trace each modified spatial factor for an exact label $r$ has scalar multiplier $3t^2+3t' g_r$, with $g_0=0$ and $g_r\ge1$ for nontrivial $r$ by the inherited energy estimate. The other spatial faces carry their original factors. For fixed exact spatial labels the test on the temporal side is a positive quadratic form by the same reflection. Consequently each product of the two multipliers can be decreased to $(3T^2)^2(1+g)^j$ before summing, even though individual off-diagonal arm entries can be signed. Multiplying by $2T^2$ proves the displayed bound.

For $u>0$, expand the nonnegative squares
$$
 \sum_j (f_j+u)
 \left(x-\frac{e}{f_j+u}\right)^\top C_j
 \left(x-\frac{e}{f_j+u}\right) \ \ge\ 0.
$$
This eliminates every unknown entry. The resulting comparison is
$$
 \boxed{U(x)\ \ge\
 H\left[x^\top W x+g\left(2e^\top W x-u x^\top W x
 -\sum_j\frac{S_j}{f_j+u}\right)\right].}
$$
It applies to any feasible common tensor, even if every exchange entry can change. It cannot by itself establish that a full tensor exists at some other assignment.

## Short check and reproducibility

Take $d=2$, $u=1$, and $x=(1.6,0,1.7,0,1.7,0.2,0,0)$ on even indices in increasing order. On the incoming assignment witrich31, $U(x)$ is approximately 0.00766899520725 and the right hand side approximately 0.00782315633026. The required value exceeds the supply by about 2.01 percent. The simpler choice $d=4$, $u=0.55$ and $x=3e_0$ has supply 0.02305090502523 and requirement 0.02325863907550. The two numerical checks are in diag32arm.py.

The module fourarm32.py encodes $u$ and the eight even coordinates of $x$ in units of $10^{-5}$. All right and left terms are combined by orbit first. Each coefficient of the left side minus the right side is rounded up on the nonnegative probability column, using grid $10^{-18}$, before clearing denominators. Discovery uses floating point to suggest supports on subsets of the eight even coordinates. The 90 original records fail by integer pairing on witrich31, covering the three inequivalent masks 0, 2 and 4. The small examples above are separate diagnostics. None of the tests relies on a numerical solver reaching an optimum.
