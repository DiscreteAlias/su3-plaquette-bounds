# Uniform convergence of the inverse plaquette curve

On $I=[6,6.4]$ put $a=0.03165775868505$. For each real plaquette value $v$, define the coupling

$$
b_L(v)=\operatorname*{argmin}_{b\in I}\,[p_L(b)-bv].
$$

For finite $L$ this inverts $u_L$ on its range and returns 6 below that range and 6.4 above it. The same definition with $p_\infty$ gives a single coupling even when the limiting pressure has a corner. Every slope in the jump then maps to the same coupling.

For all even $L\ge n\ge4$, including $L=\infty$,

$$
\boxed{\displaystyle
\sup_{v\in\mathbb R}|b_n(v)-b_L(v)|<\frac{11.064}{\sqrt n}.}
$$

The estimate needs no upper bound on the susceptibility. It controls the coupling error at fixed plaquette. It does not establish differentiability at 6.4 or bound the vertical width of a possible jump.

**Proof.** By the [color curvature bound](color_curvature.md), $p_L(b)-ab^2/2$ is convex on $I$. This passes to its pointwise infinite-volume limit. In particular each minimizer exists and is unique. For $F_L(b)=p_L(b)-bv$ and $x=b_L(v)$, strong convexity gives $F_L(y)-F_L(x)\ge a(y-x)^2/2$ for $y\in I$. This holds at a constrained endpoint as well, by testing minimality at $(1-s)x+sy$, dividing by $s>0$ and letting $s\downarrow0$.

The [tree pressure error](envelopes.md) is bounded by $3.87490/n$ **throughout** $I$. Indeed for $z\ge1$ the derivative of $H_z(b)-\log c(b)$ is $(\log c)'(zb)-(\log c)'(b)\ge0$ by convexity, so the upper endpoint suffices. With $D=p_n-p_L$, the volume comparison gives $0\le D\le E_n^{\rm tree}(6.4)<3.87490/n$. Add the two minimizer inequalities with $x=b_L(v)$ and $y=b_n(v)$ to obtain

$$
a|y-x|^2\le D(x)-D(y)\le E_n^{\rm tree}(6.4).
$$

Now $a\cdot11.064^2>3.87529$. This proves the uniform bound. Its worst-case value only improves on the length of $I$ for fairly large $n$. If the smaller [two-geometry error](pointwise.md) is available at $x$, it can replace the last upper bound.

**Forward comparison.** For $b-r,b\in I$ and finite $L\ge n$, strong convexity at each of the two volumes gives

$$
u_L(b)\ge \frac{p_L(b)-p_L(b-r)}r+\frac{ar}2
\ge u_n(b-r)+ar-\frac{E_n(b)}r,\qquad r>0 .
$$

The analogous upper estimate is $u_L(b)\le u_n(b+r)-ar+E_n(b)/r$ when $b,b+r\in I$. At $b=6.4$ and $r=0.4$, the two integrated curvature corrections give the sharper bound $u_L(6.4)>u_n(6)+0.01320770370365-2.5E_n(6.4)$ by adding the left and right endpoint inequalities for the pressure increments at $n$ and $L$ respectively. Use the unrounded rational corrections in [the integration check](color_curvature.py). Their sum is exactly $0.4$ times the checked lower estimate for the plaquette increase.
