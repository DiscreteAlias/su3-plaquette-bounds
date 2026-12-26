# Independent review of the conditional channel gain

**Verdict.** I found no obstruction to the conditional gain or its use in this certificate. Replaying the integer verifier gives $y>0.31963707127354$ and $u_L(6)>0.47161256776992$. This leaves the target open. I took the archived transfer theorem and the earlier star norm bounds as inputs.

## Fixed signed data

Take the marked axis $x$, transfer axis $t$, and transverse cube axis $r$. The two prescribed opposite labels and all six exterior labels are on $xt$ faces with exactly the same $x,t$ intervals. Each is a positive crossing kernel under either midpoint reflection. Reflection in $x$ or $t$, or their interchange, reverses *all eight* parallel orientations. Composing with global conjugation restores every label individually. Neither the two input labels nor the two exterior histograms need agree. The two interfaces use distinct endpoints even at side four. These are separate gauge changes for each reflection. No transverse symmetry of the exterior is required.

Use binary $V,A$ for the two remaining pairs. The preceding operations give the symmetric count table $(r_0,x,z;x,c,b;z,b,d)$ for specified arrangements. Its three rows are PSD Hankel triples. In particular $c$ may have either sign. With $S=x+2c+b$, $O=z+2b+d$ and $D=x+z$, the inequalities $c^2\le xb$ and $b^2\le zd$ give

$$
kS\le x+kb/(1-k)\le D+(k\sqrt{zO}-z)/(1-k)\le D+k^2O/[4(1-k)] .
$$

The same proof works after summing assignments into either table. $S$ uses one specified leg. Exterior leg flags would require a separate proof.

## Directed comparison and channel normalization

Put $a=.2965$ and $C=3t(1+a)$. The residual $(\chi_3-C)v+3ta$ has vacuum coefficient zero. On a nontrivial sector, the numerator is a sum with mixed Taylor weights $m_R(k,l)/(k!l!)$ multiplied by $k-C$. For degree at least ten, the two deficit classes inject into distinct surplus classes $(k+2,l-1)$ by $\bar3\subset3^{\otimes2}$. The weight ratios are at least $5,9/6$ respectively. Both $5(2-C)>C$ and $(9/6)(3-C)>C-1$ hold. A separate Weyl alternant computation gives the minimum over degrees one through nine above $1.64355746$, versus $C<1.64343721$. Thus the residual is a positive **kernel** under the $x$ reflection with both interior legs vacant. This yields the pairing $\ge3t(p+aD)$ for either orientation.

The two vacant legs supply two independent $1/3$ contractions. Projecting a parallel input $R$ onto $J$ gives squared factor $w_{RJ}=d_J\lambda_R/(3d_R\lambda_J)$. The norm squared per target is $p w_{iJ}w_{jK}/t^2$. Hence $3t^2(p+aD)\le\sum\sqrt{p w_{iJ}w_{jK}P_{JK}}$. For two vacant inputs $w_{01}=1/t$ and completing a square gives $P_{11}\ge9t^6[(2l-l^2)p+2laD]$. For other inputs apply Young separately. **Round the gain down before substituting a possibly negative lower bound for $D$**, justified by $D\ge0$ and $0<l<2$. The implementation is equivalent to this order. Final ceilings weaken the rows since the table entries are nonnegative.

## Signed cube and possible improvements

Outward face orientations pair identical labels by reflected conjugation. Global conjugation compensates orientation-reversing cube symmetries. Enumerating all ordered assignments gives 126 coordinates, 32 potentially signed, and 34 slice representatives. An identical opposite pair gives a nonnegative diagonal bounded above by a four-side marginal. A principal minor bounds the other entries in modulus by one. Thus the affine encoding is valid. The negative coefficient of the old cap variable in each selected star metric comes solely from $8gw(p+\rho D)$ in the gain, and the circulation row uses the same cap comparison. The independent derivative check gives $\delta_H>1.9436\delta$, validating the extra $.9436D_H$ in both.

A further valid refinement is the directed gain $.2965D+.2970D_H$ where $D_H$ restricts the active cap to degree at least two. The directed coefficient ratio there is at least $2.020>3t(1+.5935)$. For degrees two through eleven the minimum exceeds $2.02097584$. For larger degrees pair $k=0,1,2$ with $(k+4,l-2)$, using weight ratios at least $132/24,110/120,90/360$. This would need the corresponding conditional cap masses or an aggregation over events. Also averaging both orientations at fixed data gives the real insertion gain $\rho D$ on the mean of the two bounds. Keep their separate target sums, since signed conditioning can break equality of the two target probabilities. Neither refinement is credited in the replay above.

Run `python3 -B fresh/conditional/independent.py` from the root for the separate degree, derivative, split, index and row checks. All 4,176 events and 2,779 packed row selections before deduplication passed. The script checks arithmetic, while the kernel and normalization arguments are analytic.
