# Conditional tests on one elementary cube

Use the [positive slab](slab.md) and its [two-end vacuum comparison](layer30.md) at $\beta=32/5$. These tests concern a projection of one physical state on the twelve spatial links of the cube. They require a common binary law for all six faces and draw on off-diagonal matrix elements on a selected face. They do not reconstruct the full quantum state from this projection.

## Ordered words and reflection

For one elementary cube the first four bits record the $x$ links in lexicographic order of $(y,z)$, the next four the $y$ links ordered by $(x,z)$ and the last four the $z$ links ordered by $(x,y)$. A bit distinguishes the trivial representation from the sum of all others. Call the ordered probability $p(w)$ for a binary word $w$ indexed from zero. The existing 144 cube columns are orbit masses under coordinate permutations and axis reversals. The sum over ordered words therefore uses the mass divided by orbit size. The code multiplies by 48, the group order, before removing common factors.

Reflect in $x=1/2$. The crossings have bits $d=(w_0,w_1,w_2,w_3)$. The two halves have bits $a=(w_4,w_5,w_8,w_9)$ and $b=(w_6,w_7,w_{10},w_{11})$. Pack bit tuples least significant bit first. For every fixed $d$ and real profile $v$ on the sixteen half labels, test G is

$$
 \sum_{a,b} v_a v_b p(w)\ge 0.
$$

Indeed at each fixed crossing the temporal face gives a positive kernel for an exact representation. Summing over the specified set preserves positivity. The other prescribed temporal faces form a half function and its reflected conjugate, because each binary bin is closed under conjugation. The same bond argument applies using the second periodic plane at side four. Thus the complete half-face matrix is positive semidefinite. Each profile gives a linear inequality in the original orbit columns.

## Conditional insertion

Use the face $z=0$, with active links indexed by $0,2,4,6$. The two spectator crossings now give $d=(w_1,w_3)$. Put $a=(w_5,w_8,w_9)$ and $b=(w_7,w_{10},w_{11})$. For a fixed $d$ let $p^i_{ab}$ denote the ordered word with all four active bits equal to $i$. Only the reflected halves may differ.

Trace the slab density over the complement of the active face after projecting the eight spectators onto the prescribed event. Denote the resulting unnormalized positive operator by $R_{ab}$. The unit vacuum is $o$ and the unit real trace vector on the face is $f=(\chi_3+\chi_{\bar 3})/\sqrt 2$. Define $Y_{ab}=\langle f,R_{ab} f\rangle$. Entrywise we have

$$
 \langle o,R_{ab}o\rangle=p^0_{ab},\qquad 0\le Y_{ab}\le p^1_{ab}.
$$

The upper bound holds since both trace terms have nontrivial representation on every active link. The two terms and their interference are retained in the same ray.

The two-end comparison gives $Y-18t^6 p^0\succeq0$ as a matrix on the eight half labels. In detail, opening the active vacuum removes the four active temporal factors. Inserting $f$ at each end restores a factor $t^2$ per end from $K^{1/2}$ and a real trace at that end. At either end, the modified spatial crossing kernel $v_{\rm W}t^2f$ dominates $3\sqrt2\,t^3v_{\rm W}$ in positive character order by the fundamental comparison. The difference of the products is a sum of positive kernels by replacing one end at a time. All other crossing factors are unchanged positive kernels, including the two conditioned spectator crossings. The additional three spectator factors on each half enter the same reflected quadratic form. No pointwise sign of the matrix difference is used. The vacuum matrix $p^0$ is itself positive semidefinite by G.

Take $c=145210970538259/10^{15}\le18t^6$ as reconstructed from the lower enclosure of $t$. For every integer profile $v$ on the eight half labels, test Y is

$$
 \sum_{a,b}\left[\max(v_av_b,0)p^1_{ab}-c\,v_av_b p^0_{ab}\right]\ge 0.
$$

This follows by replacing each priced $Y_{ab}$ by its upper bound when the coefficient is positive and by zero when negative. The positive part is necessary because the inequality $Y_{ab}\le p^1_{ab}$ is entrywise. The same test applies after any cube symmetry. Each use is priced on one common set of 144 orbit masses. None of the masses are frozen at their values in a test assignment.

## Exclusion after eliminating every cube mass

A three-profile certificate uses just the Y tests at zero-based positions 173, 175 and 176 of the cube plan. The profile and crossing-mask pairs are

| Crossing mask | Profile |
|---:|---|
| 0 | $(0,1000,111,0,111,0,5,0)$ |
| 1 | $(1000,266,117,100,729,411,0,0)$ |
| 1 | $(468,1000,36,0,0,453,38,29)$ |

The first list of the certificate gives positive integer multipliers for those primitive rows. The second gives signed multipliers for 42 of the existing equality rows. In the sum every one of the 144 cube columns has a strictly negative coefficient. Drop them all, which only increases the value on any nonnegative assignment. The resulting necessary inequality involves just 1,146 columns of the wing and shared tables. Its integer scalar product with the archived assignment is strictly negative. Thus **no choice of the 144 binary cube masses** can repair those three tests while preserving the archived wing and shared marginals. Other changes to the marginals remain possible. This exclusion by itself gives no numerical improvement in the plaquette objective.
