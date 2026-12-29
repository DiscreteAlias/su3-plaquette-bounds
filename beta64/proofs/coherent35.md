# Sharing the vacuum-to-trace coherence on the cube

Use the [conditional cube](cube34.md), the [common six-face charge](cubeall34.md), and the [one-end and two-end comparisons](layer30.md). The [two-copy argument](../../pressure/moments.md) motivates retaining the exchange of two local copies before projecting onto the twelve-link probabilities. The calculation below uses an exact positive slab state. It needs neither a representing measure for an arbitrary moment table nor a claim that the archived list realizes the complete hierarchy.

## A two-copy inequality

On an active face and a fixed spectator event, let $R$ be the unnormalized positive reduced density, $o$ the vacuum, $f$ the normalized real trace vector, $h=\sqrt c$ and $c=145210970538259/10^{15}$. Set
$$
 P=c\langle o,R o\rangle,\qquad Y=\langle f,R f\rangle,\qquad
 A=h\operatorname{Re}\langle f,R o\rangle .
$$
These variables retain the transition amplitude between the vacuum and the trace. Testing $R\otimes R$ on the antisymmetric vector $h(o\otimes f-f\otimes o)$ gives
$$
 2(PY-c|\langle f,R o\rangle|^2)\ge0,\qquad A^2\le PY .
$$
For every fixed pair of spectator crossing bits, the half-label matrices $E=A-P$ and $D=Y-2A+P$ are positive semidefinite. To see this use the same two ends as in the conditional cube comparison. The character coefficients of the spatial crossing kernel times $t^2 f-h$ are nonnegative since $h\le3\sqrt2\,t^3$. Use this difference at one end, the ordinary kernel at the other and average placements for $E$ after multiplying by $h$. Use the difference at both ends for $D$. The spectator crossings preserve positivity, with the remaining factors in reflected halves. These are matrix inequalities. Individual entries of $E,D$ need not be nonnegative.

## Eliminating the shared transition

Use the [same frame conventions](cubeall34.md) for crossing counts $d$ and half indices $a,b$. In each of the two families choose three matrices given as sums of outer products of integer vectors of length eight. Price $E$ by the first family and $D$ by the second. Sum over the 48 frames. A particular face occurs in eight frames. For that face and a fixed spectator event all eight contributions use the same $P,A,Y$. The real trace vector is invariant under cyclic change of the starting corner and reversal. Write $F,B$ for the respective sums of the eight price entries. The total of the contributions
$$
 (B-F)P+(F-2B)A+B Y
$$
is nonnegative after summing over faces and spectator events.

For an arbitrary positive integer $k$ and $S=100000$ the two-copy inequality implies
$$
 2S|A|\le\lceil S^2/k\rceil P+kY.
$$
This holds also at a zero population. Put
$$
 V=2S(F-B)-|F-2B|\lceil S^2/k\rceil,\qquad
 H=\max\{0,2SB+|F-2B|k\}.
$$
Then $H Y-VP$ bounds $2S$ times the displayed contribution from above. A different integer $k$ can be used on every symmetry class. A class is indexed by the sorted list with multiplicity of the eight numbers $64d+8a+b$ for that face. There are 51 distinct lists across all cube orbits, ordered lexicographically. They depend only on the eight spectators, hence are identical on corresponding vacuum and occupied words.

At a binary word $w$ add the $V$ for its wholly vacant faces and call the result $V(w)$. Each wholly occupied face contributes its $H$ to the joint charge of the state on $w$. All other faces have zero image price. Use the integer cap $u(w)$ of the six-face comparison on these six nonnegative weights. Both coefficients are constant on each cube orbit because all frames have been summed. The resulting necessary inequality in the original orbit masses is
$$
 \sum_w [u(w)-cV(w)]\,p(w)\ge0 .
$$
Here the sum can be over ordered words with ordered probabilities, or over orbit representatives with orbit masses.

The [integer generator](../src/coherent35.py) checks each input price and constructs exactly this row. The profile search may use approximate trial values because the row holds for every allowed choice. A violation at a trial point does not by itself establish a higher lower bound.

## A strict obstruction after eliminating every cube variable

The [projection check](../src/projection35.py) takes a local rational example derived from the preceding unrestricted trial. Retain only the 42 equalities used by the certificate. They involve all 144 cube coordinates and 1,167 neighboring wing and shared coordinates. The neighbor numerators were chosen by rounding the numerical coordinates on a $10^{-12}$ grid, then scaling by 106,848. The cube masses were found separately using a local feasibility search and rational elimination. Use the common denominator $N=106848000001952838$, the sum of the cube numerators.

All coordinates of this example are positive. It satisfies those 42 equalities exactly. It strictly passes the 242 earlier conditional tests, 99 simultaneous six-face tests and 27 new ordinary reflection profiles. It fails 207 of the 221 coherence tests.

More strongly, **no reassignment of the 144 cube masses suffices at these neighboring values**. Add the certified positive multiples of 21 earlier conditional rows, eight new ordinary reflection rows and six coherence rows, together with signed multiples of the 42 equalities. Every cube coefficient in this sum is strictly negative. Deleting these terms only increases its value for nonnegative cube coordinates. What remains is a necessary inequality $b\cdot z\ge0$ in the 1,167 neighboring values alone. The checker verifies the strict inequality
$$
 b\cdot z < -10^{-8}\sum_j |b_j|
$$
on the rational example. Thus even perturbing every neighboring value by at most $10^{-8}$ cannot repair the failure. This is a statement about the displayed projection. No feasibility of the example for the rest of the program is asserted.
