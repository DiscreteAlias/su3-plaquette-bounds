# A common color comparison for the pressure curvature

The [local variance calculation](curvature.md) admits a sharper estimate for the traceless Hermitian components of the six holonomies based at a link. It gives, for periodic even $L\ge4$ and $6\le t\le6.4$,

$$
u_L'(t)>0.03165775868505,\qquad
u_L(6.4)-u_L(6)>0.01320770370365.
$$

Write $D_L=p_L(6.4)-p_L(6)$. The two integrated comparisons are

$$
0.4u_L(6)+0.00267886966056
< D_L <
0.4u_L(6.4)-0.00260421182089.
$$

These constants use no initial numerical plaquette estimate. Inserting the [conditional certificate at six](../beta6/README.md) gives $D_L>0.19204366940588$. The requested increment $0.211108$ remains open. It would follow from $u_L(6)\ge0.521072826$. To reach $u_L(6.4)>0.527770$ directly, either $D_L\ge0.208503789$ or $u_L(6)\ge0.514562297$ would suffice. Neither sufficient input has been obtained.

## A pair of temporal insertions

Use the notation $T_a,x,y,m_r,M_{j,r},Y_r,Q(M)$ and $E_*$ of the local variance calculation. Let $w(U)=e^{tx}$ and $c_r$ its character coefficient at $t$. For any irreducible unitary representation $\pi_r$ of dimension $d_r$ put

$$
R_a(U)=\operatorname{Re}\operatorname{Tr}(T_a U),\quad
I_a(U)=\operatorname{Im}\operatorname{Tr}(T_a U),\quad
X_{r,a}=\frac{d_r}{c_r}\int R_a(U)w(U)\pi_r(U)^*\,dU .
$$

Each $X_{r,a}$ is Hermitian because $R_a(U^*)=R_a(U)$. Conjugating $U$ rotates the generator basis orthogonally. Thus $\sum_a X_{r,a}^2$ commutes with $\pi_r$ and equals $C_R(r)$ times the identity.

For two distinct faces $i,j$ that start with the same oriented link $e$, write $W_i,W_j$ for the holonomies based at that start. We claim

$$
 E\sum_a R_a(W_i)R_a(W_j)\le E_* C_R(r).
\tag{1}
$$

Take $e$ as the time link from site $z$ in a spatial slice. Choose all six incident spatial links oriented outwards from $z$ on both slices. Write $U_i,V_i$ for these links on successive slices, and $g$ for the intervening time links. Then $W_i=g_z V_i g_{z_i}^* U_i^*$. In the convolution kernel $w(U_i V_i^*)$ insert $R_a(U_i V_i^*)$ on link $i$ and likewise on $j$, then sum over $a$. Applying the gauge projection on the primed slice gives exactly the two desired insertions, since the inverse holonomy has the same $R_a$. The contracted kernel commutes with the gauge projection by simultaneous gauge invariance. Individual components need not do so.

In the two representation slots the convolution multiplier, divided by the positive unmodified multiplier, is $\sum_a X_{r_i,a}\otimes X_{r_j,a}$ on the outgoing indices, up to transposing both factors in a coefficient basis. This follows by substituting $V=A^*U$ in the one-link convolution on $\pi_r(V)$. The two slots commute. Squaring their Hermitian differences bounds this sum above by $(C_R(r_i)+C_R(r_j))/2$ times the identity. Restrict to the gauge-invariant subspace and trace against the positive slab remainder as in the [transfer comparison](pressure.md). The two marginals agree by symmetry, giving (1). The insertions are absolutely summable in the trace-class Fourier expansion. Multiplying a character by a fixed fundamental matrix coefficient gives a partial trace on a finite tensor product, with trace-norm cost bounded by a constant times the original dimension. The resulting series is bounded by a constant times $\sum_r d_r c_r=e^t$. The scalar upper bound is integrable by the estimate $C_R\le24m_r^2$ below.

## Computing the normalized squared norm

Write $S_+(r),S_-(r)$ for the constituents of $r\otimes3$ and $r\otimes\bar3$. For $r=(i,j)$ the Casimir in our normalization is $C_2(r)=(i^2+ij+j^2+3i+3j)/3$. One has

$$
 C_R(r)=\frac14\sum_{\sigma=\pm}
 \left[
 \sum_{s\in S_\sigma(r)}\frac{d_r}{d_s}\frac{c_s^2}{c_r^2}
 -\frac13\left(\sum_{s\in S_\sigma(r)}\frac{c_s}{c_r}\right)^2
 \right]-\frac{9C_2(r)}{t^2}.
\tag{2}
$$

To see this, use the same normalized transform as for $X_{r,a}$ on the two functions $\operatorname{Tr}(T_a U)=R_a+iI_a$ and its complex conjugate. Sum squared Hilbert–Schmidt norms over $a$ and divide by $d_r$. For the first function the result is

$$
\frac{d_r}{2c_r^2}\int w(U)w(V)\chi_r(UV^*)
\left[\operatorname{Tr}(U^*V)-\tfrac13\overline{\operatorname{Tr}U}\operatorname{Tr}V\right]dU\,dV
$$

by generator completeness. The first integral term before its prefactor gives $\sum_{s\in S_-(r)} c_s^2/d_s$, by expanding $\chi_r\chi_{\bar3}$ and integrating $\pi_s(U)\pi_s(V)^*$. The product of traces before its factor $-1/3$ gives $(\sum_{s\in S_-(r)}c_s)^2/d_r$ by integrating the two central multipliers separately. Conjugating the inserted function yields the other group. Averaging the two norms gives the sum for $R_a$ and $I_a$ by the parallelogram identity. Since $D_a w=-(t/3)I_a w$, integration by parts gives the normalized transform of $I_a$ as $-3iT_a^{(r)}/t$, with $T_a^{(r)}$ the Hermitian generator in $\pi_r$. Its summed squared norm divided by $d_r$ is $9C_2(r)/t^2$. This proves (2).

As $d_r\le3d_s$ in either group by the reverse tensor rule, each bracket in (2) is at most $\frac83(\sum_s c_s/c_r)^2$. Both groups together have sum of ratios $6m_r$. Hence $C_R(r)\le24m_r^2$.

## Sharpened spectral comparison

For $H=(U+U^*)/2$ one has $\operatorname{Tr}(H-xI)^2=2\sum_aR_a(U)^2$. In the expansion for $M_e$ retain the six single-face terms and apply (1) to the 30 ordered cross terms. Each previous cross estimate was $E\sum_a R_a^2=\tfrac34E[(1-x)^2-3y^2]$. The coefficient in the variance denominator is $\tfrac43\cdot\tfrac5{216}\cdot2\cdot30=50/27$. Thus replace $W$ of the local variance calculation by $E_*W_r^+$, where

$$
\begin{aligned}
 W_r^+ &=
 \frac{23M_{2,r}+40m_r^2-27Y_r}{63}
 +\frac{25}{189}\left[C_R(r)-\tfrac34(1-2m_r+M_{2,r}-3Y_r)\right] \\
 &=\frac{25}{63}M_{2,r}+\frac{40}{63}m_r^2
 -\frac{11}{756}\sum_{s\subset r\otimes 3\otimes\bar3}\frac{c_s}{c_r}
 +\frac{25}{189}C_R(r)-\frac{25}{252}(1-2m_r).
\end{aligned}
$$

Count constituents with multiplicities in the last sum. Set

$$
A=-0.6495,\quad B=1.93,\quad C=0.06,\quad f=3/5,
\qquad P(x)=(1-x)(x+1/8)^2(x-3/8)^2.
$$

The tested estimate, with $P_j$ the coefficient of $x^j$, is

$$
 W_r^+ +f\sum_j P_j M_{j,r}\ \le\ A+B m_r-C(t-6).
\tag{3}
$$

Its expectation bounds $E_*W_r^+$ since $E P(x)\ge0$.

For $i+j\ge20$, drop the negative character sum and use $C_R\le24m_r^2$ and $m_r^2\le M_{2,r}+m_r/6$. This leaves at most $265M_{2,r}/63+240m_r/(63\cdot6)-25(1-2m_r)/252$ for $W_r^+$. In the difference of the two sides of (3), reduce the positive fifth-order term successively to order two using $M_{k+1,r}\ge(20-k)M_{k,r}/6.4$. The code checks the net coefficient at each reduction and then the constant and first-order terms using $m_r\ge20/6.4$.

For the 210 labels $i+j<20$, multiply the right side minus the left side by $t^2c_r^2$. Apply the Taylor and Bernstein checks of the local variance calculation with inner cutoff 90 and outer cutoff 32. Each product has error at most $2\cdot3^7\epsilon$, where

$$
\epsilon=\frac{3\cdot6^{91}}{91!(1-6/92)}+\frac{3^7(2/5)^{33}}{33!}.
$$

After collecting terms the sum of absolute prefactors is below 10000, including the $t^2$ factor. The total error is below $10^{-38}$. All degree-67 Bernstein coefficients exceed $10^{-26}$.

## Integration without an initial plaquette bound

Use $c=16/3$. At the left endpoint $s$ of any step of length $h_0$ the denominator estimate for $s\le t\le s+h_0$ becomes

$$
 E(\mathcal L F)^2/N\le a+v u,
 \qquad a=4+14[A-C(s-6)],\qquad
 v=-2+14B-\frac{23c}{6(s+h_0)}.
$$

Here $u=u_L(t)>0$ follows from positive Haar variance at zero and convexity. Thus $a+v u>0$. Since $a<0<v$, the square $(2a+v u)^2\ge0$ gives

$$
u_L'(t)\ge\left(\frac{c}{s+h_0}\right)^2\frac{u^2}{a+v u}
\ge\left(\frac{c}{s+h_0}\right)^2\frac{-4a}{v^2}.
$$

Run `python3 -I -B -S color_curvature.py` in the directory containing [pressure.py](pressure.py). The [checker](color_curvature.py) uses 4096 equal steps, rounding the last bound down to multiples of $10^{-18}$. Its integral bounds the plaquette increase. Integrating against $6.4-t$ and $t-6$ gives the two corrections to the pressure increment by integration by parts. The comparisons are arithmetic checks conditional on the preceding analytic estimates.

## Allowing the coefficients to vary with the coupling

The same inequality (3) holds with the new choices

$$
 A=-0.65246,\qquad C=0.019,\qquad
 B(t)=1.9355-0.09(t-6),\qquad f(t)=0.528+0.21(t-6).
$$

Keep $P$ unchanged. The finite check adds the linear factors of $t-6$ to the two affected terms before the same Bernstein conversion. The degree remains at most 67 since the term with $C$ already includes this factor. The sum of absolute prefactors is again below 10000. For the tail, the coefficient from successive reductions of the negative fifth-order term in (3) is positive in the slack after bringing it to the right. Use the minimum $f(6)$ for the resulting second-order contribution, the maximum $f(6.4)$ on the subtracted $P_0,P_1$ terms and the minimum $B(6.4)$ for the first-order term. The checker tests all signs.

In the denominator estimate on $[s,s+h_0]$ take $B(s)$ since it decreases, and continue to use $s+h_0$ in the last term of $v$. The [same script](color_curvature.py) checks both sets of coefficients. With the varying coefficients on 32,768 steps this gives

$$
 u_L'(t)>0.03179278621669,\qquad
 u_L(6.4)-u_L(6)>0.01323806392584,
$$

$$
 0.4u_L(6)+0.00268359562888
 <D_L<
 0.4u_L(6.4)-0.00261162994145 .
$$

The conditional result at six now gives $D_L>0.19204839537420$. For the goal $D_L>0.211108$, an input $u_L(6)\ge0.521061011$ would suffice. For $u_L(6.4)>0.527770$ it would suffice instead to establish **either** $D_L\ge0.208496371$ **or** $u_L(6)\ge0.514531937$. These stronger inputs are open.
