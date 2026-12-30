# A complex trace excludes the four-face witness

The [four-face point](plane38.md#measuring-the-increase-after-readjustment) admits one positive matrix measure with every prescribed real-trace product. It fails a test involving the imaginary part of just one of those traces. This excludes the point and a neighborhood in vertex coordinates. The change in the optimal value under the extra constraint remains unknown.

## A square coupling the two axial sectors

Use the [same reflection](delete35.md) and conditional axial vector $\psi$ in label order $(1,3,\bar3,6,\bar6,8,H)$. Here $H$ pools the remaining labels. Choose one plane face $V$, sum out the other three, and write

$$
 \chi=\operatorname{Tr}V,\qquad X=\chi+\bar\chi,\qquad
 Y=\chi-\bar\chi,\qquad w=e^{(32/5)X/6}/c .
$$

Define three real coefficient vectors

$$
\begin{aligned}
 P&=(0,10,-10,50,-50,0,0),\\
 R&=(0,0,0,-6,6,0,0),\\
 S&=(2,-10,-10,-25,-25,-5,-40).
\end{aligned}
$$

Take $U=(P+XR)^T\psi/50$ and $W=Y S^T\psi/50$. Both are imaginary. Conjugating the links changes the sign of $U$ through the two differences of axial labels and the sign of $W$ through $Y$. Their product with one factor conjugated is even, so averaging over charge conjugation retains this cross term.

Put $I(F)=\mathbb E[F/w]$ and let $A=I(|U|^2)$, $B=2\operatorname{Re}I(U\bar W)$ and $C=I(|W|^2)$. Under the conditional reflection argument, for every real $\lambda$,

$$
 0\le I(|U+\lambda W|^2)=A+\lambda B+\lambda^2 C,\qquad
 B^2\le 4AC.
$$

At the rational four-face point the [verifier](../src/phase38.py) proves $A,C>0$, $B<0$ and

$$
 \boxed{B^2/(4AC)>1.57353},\qquad
 \boxed{A+B+C<-0.00045302}.
$$

The ratio compares squared cross terms. It has no direct interpretation as a percentage change in the plaquette bound.

## Two evaluations from vertex masses

Sum the ordered masses over the three unused plane indices to get $C_i(a,d)$ in the [one-face convention](boundary35.md), including the conjugation on the reflected axial index. With $q_i=\alpha_i\chi_i/w$, each character $\chi_i$ in a numerator contributes $C_i(a,d)/\alpha_i$. The direct expansion uses

$$
\begin{aligned}
 X^2&=2+\chi_3+\chi_{\bar3}+\chi_6+\chi_{\bar6}+2\chi_8,\\
 XY&=\chi_{\bar3}+\chi_6-\chi_3-\chi_{\bar6},\\
 Y\bar Y&=2-\chi_3-\chi_{\bar3}-\chi_6-\chi_{\bar6}+2\chi_8 .
\end{aligned}
$$

In particular, since $\bar Y=-Y$, the coefficient of $\psi_a\bar\psi_d$ in $50^2(U\bar W+W\bar U)$ is

$$
 (S_a P_d-P_a S_d)Y+(S_a R_d-R_a S_d)XY .
$$

The verifier sums the integer coefficients for each character before applying rational bounds on its reciprocal weight. It bounds the ratio from below using the upper endpoints of $A,B,C$ with the checked signs.

For a separate evaluation at $\lambda=1$, use the triple $(P_a,R_a+S_a,R_a-S_a)$ on $(1,\chi,\bar\chi)$ for each axial index. Its largest absolute coefficient is 50. The [character product checker](../src/proved.py) with layout TIII gives an upward rounded row $L$ with 1,521 nonzero coefficients at scale $10^{18}$. For the normalized vertex vector $p$ the two upper enclosures for the square agree within $10^{-17}$. By the [centered coefficient estimate](plane38.md#exact-tests-on-the-continuous-domain), any normalized vertex vector $q$ passing the test satisfies

$$
 \|q-p\|_1\ge\frac{-2L\cdot p}{\max L-\min L}>0.00095564 .
$$

## Additional data to test

A first extension could retain $s=\operatorname{Re}\chi$ and $t=\operatorname{Im}\chi$ on one face, with all seven functions $1,s,t,s^2,st,t^2,w$ against a common positive matrix measure on the SU(3) trace region. Use sums of conjugate axial labels and their differences divided by $i$ to obtain a real basis. The five even functions match 18 within-sector entries each. The two odd functions match 10 entries between the two sectors each. This gives 110 scalar matches, including the 72 from the real projection. Sharing the real marginal with the entire four-face measure would retain its restrictions while testing these additional data. The [four-face extension](trace39.md) now gives a strict lower bound on the gain when complex data are retained on all four faces. The effect of this single projection in isolation remains open.
