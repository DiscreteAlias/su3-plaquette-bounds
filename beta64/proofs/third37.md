# A three-face square excludes both two-face witnesses

This test is outside the [two-face optimization](two37.md). It excludes both certified points, including the one supporting the upper endpoint 0.50248478340765. It gives no measured increase of the infimum after another readjustment.

## A third face on the same plane

Keep the same [site reflection](delete35.md) and the two opposite traces $z,t$. Let $r$ be the centered trace of one face in the remaining transverse pair. All three faces lie on the fixed plane and share the time link. Sum out the fourth plane face. Write $\psi_a$ for the conditional positive-half axial label. Set

$$
 F=z+t,\qquad G=zt,\qquad W=\psi_0-4(\psi_1+\psi_2).
$$

The following expression is real because the two fundamental labels are conjugate and labels $0,5,6$ are self-conjugate.

$$
\begin{aligned}
 P_0 &= GW+(12F-34G)\psi_5+(-7+9F-23G)\psi_6,\\
 P_1 &= 2GW+(16F-41G)\psi_5+(-10+18F)\psi_6 .
\end{aligned}
$$

With $f$ the positive normalized weight of [the two-face test](two37.md), define

$$
 I(H)=\mathbb E\left[\frac{H}{f(z)f(t)f(r)}\right],\qquad
 A=I(P_0^2),\quad B=I(2rP_0P_1),\quad C=I(r^2P_1^2).
$$

In any physical state the matrix with diagonal entries $A,C$ and off-diagonal $B/2$ is positive semidefinite. In particular $B^2\le4AC$ and $I((P_0+rP_1)^2)=A+B+C\ge0$. Each monomial has degree at most two in each trace after squaring, so the original vertex masses determine the three entries. The extra information here is their dependence on $r$. No such dependence is tested by adding more moments of $z,t$ alone.

## Two evaluations on the same rational points

| Point | Strict upper bound on $A+B+C$ | Strict lower bound on $B^2/(4AC)$ | Excluded radius in normalized vertex $\ell^1$ distance |
|---|---:|---:|---:|
| Repaired trial | $-0.00003051728670$ | 1.00095 | 0.0000009824 |
| Interpolated point | $-0.00051077390463$ | 1.01265 | 0.0000164432 |

The [checker](../src/third37.py) forms a signed direction on 189 character coordinates. On each plane slot the triples $(9,0,0)$ and $(-3,2,2)$ represent $9$ and $9z$ in the basis $(1,\chi_3,\chi_{\bar3})$. The tensor therefore represents $729(P_0+rP_1)$ before taking the conditional square. The largest coefficient has magnitude 5,994. Evaluate the [character product table](../src/proved.py) with layout TTTI and upward rounding. Its integer comparison $L$ has 1,191 nonzero coefficients. At normalized vertex masses $x$ the upper enclosure for the square is

$$
 \frac{5994^2}{729^2\,10^{18}}\, L\cdot x.
$$

Independently, expand the 19 monomials directly in the centered variables. Group ordered masses first, then apply the three real [one-face coefficient maps](boundary35.md) with directed bounds. This separates $A,B,C$ and checks the squared ratio. The upper enclosures on the total from both computations differ by less than $10^{-15}$.

For two normalized mass vectors the change in $L\cdot x$ is bounded by half the range of $L$ times their $\ell^1$ distance. This follows by subtracting the midpoint of the coefficient range from every entry. The range includes zero. Thus the negative signed comparison excludes a neighborhood of each point as well as the point itself.
