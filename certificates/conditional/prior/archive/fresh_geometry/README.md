# Adjacent geometry and an additional vertex inequality

The corrected incidence equation on p. 4 of the submitted Adjacent note passes. Independent reconstruction recovers the 1,685 added homogeneous equations, including multiplicities, and the signed continuation row on p. 3. A stronger application of the same vertex argument excludes both supplied assignments from a consistent local law. This leaves the finite LP certificates and their stated scope intact.

## A 13-coordinate separation

Let \(B_*\) denote the joint mass of a vacant mark with exactly one occupied leg among all eight legs, that leg of degree at least two, and its own opposite vacant. Allow the other three opposites to be arbitrary. In the paper's one-based count notation this is

\[
B_* = \sum_{g_7=1,\ g_1+g_3+g_8=3} P_g.
\]

There are ten terms. Let \(V\) be the total vertex mass with precisely two occupied links, both higher, on distinct axes. The three allowed orbit representatives in the code are \(((0,0),(0,3),(0,4))\), \(((0,0),(0,5),(0,5))\) and \(((0,0),(0,6),(0,6))\). The last contains unresolved labels. The necessary row is

\[
\boxed{2V-3B_*\ \ge 0.}
\]

At one endpoint consider the event that the mark is vacant and exactly one of the four transverse incident links is occupied, with a higher label. The last unknown link is collinear with the mark. The singlet condition forces its outward label to be the dual of the higher one. Conversely, at any vertex counted by \(V\), exactly two out of the six possible outward marks realize this event. They point opposite the two occupied links. Signed coordinate symmetry thus gives probability \(V/3\) at each endpoint. Every occurrence of \(B_*\) realizes the event at exactly one endpoint. Summing over both proves the inequality.

| Archived assignment | \(B_*\) | \(2V/3\) | Excess \(B_*-2V/3\) |
|---|---:|---:|---:|
| Near minimizer | 0.042297967750 | 0.003194058647 | 0.039103909102 |
| Stronger point | 0.005134715571 | 0.000830774121 | 0.004303941449 |

Each displayed decimal is rounded down with error below \(10^{-12}\). These are violations of the *extra* row. They do not certify a larger objective minimum. Different assignments with the same objective or the same square coordinates would require separate checks.

## Incidence, signs and multiplicities

Write the square vertices as \(p,q=p+x,r=p+y,s=p+x+y\). Its cyclic edges in probability order are \((pq,sr,qs,rp)\). Interchanging \(x,y\) at fixed \(p\) gives \((pr,sq,rs,qp)\), hence bits \((B,A,C,m)\). All four orientations reverse. The two incident \(z\)-edges at \(p\) stay fixed. These six edges exhaust the shared set of the two perpendicular stars. The parallel stars share just their central square. Their two nine-edge exteriors are disjoint and are exchanged by \(y\mapsto1-y\), including on side four. The two bond reflection planes have distinct endpoint layers \(0,1,L/2,L/2+1\).

The starting leg enters \(p\), so the two outward labels at the corner are \((e,\bar b)\). A sole higher \(b\) forces the outward continuation in direction \(-x\) to have cyclic label \(b\). A sole far leg \(a\) instead forces the continuation in direction \(+x\) to carry \(\bar a\), which equals the reversed leg's cyclic label. Summing over four directions and two endpoints gives the factor eight on p. 3.

The orbit averages use 16 symmetries for the ordered wings, 48 for the cube and 96 for a vertex including global conjugation. Averaging all group elements accounts for stabilizers. For signed squares, reflection reversing the marked axis followed by conjugation interchanges the two legs. Reflection across the legs followed by conjugation interchanges the two parallel marks and their counts. Distinguishing one of four transverse directions uses transitivity alone. The signed histogram multiplicity for class \(c\) is \(g_c+1\).

An elementary loop carrying the 6, averaged over origins, signed frames and conjugates, gives an exact control on both tested sizes. Of \(96L^3\) samples the bit events \((1,0,0,0,1)\), its corrected image \((0,0,0,1,1)\), and the discarded image \((0,0,1,0,1)\) occur 64, 64 and 0 times. A single square cannot contain a \(z\)-edge at \(x=0\) and a \(y\)-edge at \(x=1\). The 256 occurrences of the event on p. 3 equal eight times the 32 matching high corner events. Reversing the continuation sign gives zero. The example tests geometry only.

## Vertex and charge checks

Given the transfer law on p. 2, commutation of the simultaneous representation projections with gauge averaging and \(PH=H\) imply that every occupied sector admits an invariant tensor at each vertex. For labels of degree at most two the independent computation extracts the singlet coefficient on the diagonal torus by multiplying the product character by the Weyl alternant. With one tail the highest weight sum occurs and maximizes Dynkin degree. Its degree must reach three. With at least two tails the relaxation keeps every class. This gives 1,523 orbits.

For the scalar charge at six, write \(A_R=\sum_n W_n(R)/n!\) with \(W_n(R)\) the multiplicity in \((3\oplus\bar 3)^{\otimes n}\), and let \(\nu_R\) be the weighted mean of \(n\). The normalized convolution multiplier is \(A_R/(d_R A_0)\). Differentiation gives charge \((\nu_R-6t)/(6\delta)\). The character computation through order 48 bounds the two omitted tails by geometric majorants using \(W_n(R)\le6^n\). It verifies the separate 6 and 8 floors, and gives charge above 2.9921366614 at degree three. For degree at least six the walk length alone gives charge above 3.7607406101. This audit assumes the transfer identity and does not verify every inherited insertion inequality.

## Replay

Use Python 3.10 or later. Supply the path to the original Adjacent archive's extracted src directory.

```sh
python3 -B incidence.py /path/to/src
python3 -B periodic.py
python3 -B corner.py /path/to/src
```

The incidence check uses the archived row generator solely for comparison with its independent integer reconstruction. The periodic check is standalone. The last check reads the archived column names and the two integer point files. Its function `corner_row(keys)` returns the new inequality with sign chosen for a nonnegative left side.
