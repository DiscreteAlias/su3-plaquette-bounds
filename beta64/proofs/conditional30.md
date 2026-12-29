# A common off-diagonal entry for both spatial reflections

This calculation is for the isotropic four-dimensional Wilson measure at $\beta=32/5$ on the periodic hypercube of even side $L\ge4$. It uses the transfer normalization and directed Fourier order established in the earlier slab audit. One option also uses the earlier two-end space-time comparison. All populations are unnormalized on the indicated event.

## Near and far complete wings

Fix one of the four spatial squares at an $x$ edge $e$. Call its bit $i$ and use coordinates with displacement $+y$. Let $c$ be its opposite edge. On the $y=0$ side keep the other three complete wings of $e$, in the order $+z,-y,-z$. Each consists of its opposite edge and the two side links. On the $y=1$ side keep their reflected copies at $c$. The $y$ coordinates on the first side belong to $\{0,-1\}$ and on the second to $\{1,2\}$. There are 22 distinct links including the active four. At $L=4$ neither spectator set crosses the second bond plane. For other choices of $i$ use the cyclic order following that bit. This includes bent and straight pairs.

Let $u=(g,a,b)$ record three 3-bit masks of occupied links on one side, for opposite edges, right arms and left arms, respectively. Use the reflected ordering for $v$ on the far side. Take the physical density $K^{1/2}HK^{1/2}/Z$ on a spatial slice. Project onto both events and trace everything except the active square to obtain $R_{uv}\succeq0$. Summing $v$ gives exactly the square block from the near wings, by orthogonality on the traced factors. The identity holds for every matrix element. It also follows by retaining first the seven links of an adjacent pair and only then tracing the second private path with its prescribed event.

On the active square let $o$ be the unit vacuum and $f=(\chi_++\chi_-)/\sqrt 2$ the unit real trace vector. Set $t=\lambda_3$ and $h=3\sqrt2\,t_0^3$ with $0<t_0\le t$. Define
$$
 P_{uv}=h^2\langle o,R_{uv}o\rangle,\quad
 A_{uv}=h\operatorname{Re}\langle f,R_{uv}o\rangle,\quad
 Y_{uv}=\langle f,R_{uv}f\rangle,\qquad E=A-P.
$$
Every entry satisfies $P,Y\ge0$ and $A^2\le PY$. The three arrays are symmetric by the transverse reflection, which preserves the vacuum and real trace. A subscript $u$ alone sums $v$, and a subscript $*$ sums both.

### The two positive forms

* Reflection $y\mapsto1-y$ gives $E\succeq0$ on all 512 labels. In the restored slab the two $y$ crossings of the active square are vacant. The remaining selected temporal factors on each side are the corresponding reflected half function. The two sets of spectator links lie wholly on their respective sides. The only modified spatial crossing kernel for the lower comparison of one sign is $v_{\rm W}(\chi_\pm-3t)$, positive in the inherited Fourier order. The transfer ratio of the bare insertion is $t^{-2}$. Adding the signs and dividing by $\sqrt2$ gives the lower factor $3\sqrt2\,t^3$ on the vacuum mass. Lowering it to $h$ is valid because the unmodified vacuum matrix is itself a reflection Gram matrix.
* For every fixed $g$, reflection $x\mapsto1-x$ gives $[E_{(g,a,b)}]_{a,b}\succeq0$. The far side was summed first. The three spectator opposite links cross this plane. Each binary event is a positive sum of character kernels on the crossing. The two ordered arm masks now form the two half functions, with reversed cyclic directions paired under reflection. The same bare kernel comparison applies. Both bond arguments fix crossing links on both periodic planes by endpoint gauges. The planes have disjoint endpoint sets at all admitted side lengths.

The second statement allows a **signed** Gram price $F_u=F_g(a,b)$, $F_g\succeq0$, so that $\sum_u F_u E_u\ge0$. Both forms use the same matrix elements. No scalar inequality $A_{uv}\ge P_{uv}$ for an arbitrary unmatched pair is used.

## A linear support of the conditional matrices

Fix $0\le c_0\le1$, and put $\alpha=1-c_0^2$. Choose $q_u=1+k_u\ge1$ and $x_u\ge c_0$. Set $t_u=k_u-F_u$ and require $x_u^2\ge c_0^2+t_u$. Define
$$
 d_u=\max\left\{
 \frac{(x_u^2-t_u-c_0^2)^2}{q_u},
 \frac{(t_u+2c_0^2-2c_0x_u)_+^2}{q_u+1}
 \right\}.
$$
Then the same off-diagonal entry in the two positive forms forces
$$
 \boxed{\sum_u q_uY_u\ \ge\ \sum_u(q_u-d_u)P_u+2\alpha E_*.} \tag{1}
$$

For a pair put $Q=(q_u+q_v)/2$ and $w=\alpha+x_ux_v+(F_u+F_v)/2$. Then $\sum wE\ge\alpha E_*$ by both forms. Entrywise Young and the conditional $2\times2$ determinant give
$$
 QY_{uv}\ \ge\ 2wE_{uv}+
 \left(Q-\frac{(w-Q)^2}{Q}\right)P_{uv}.
$$
This holds for either sign of $w$. To prove $(w-Q)^2/Q\le(d_u+d_v)/2$, first note
$$
 2(w-Q)=2x_ux_v-2c_0^2-t_u-t_v
 \le (x_u^2-c_0^2-t_u)+(x_v^2-c_0^2-t_v).
$$
Cauchy gives the desired upper bound on the positive part. For the other sign suppose $t_u\ge t_v$. If $t_v\le0$ then $t_v-2x_ux_v\le-2c_0x_u$. Otherwise the function $z\mapsto z-2x_u\sqrt{z+c_0^2}$ is decreasing for $0\le z\le t_u$, so the same estimate holds. Thus $2(Q-w)\le t_u+2c_0^2-2c_0x_u$, and $q_u+q_v\ge q_u+1$. This proves the other half. Summation proves (1).

For $F=0$, $c_0=1$, the old weight choice $x=\sqrt q$ recovers a defect $(\sqrt q-1)^4/(q+1)$. Increasing $x$ slightly can reduce that defect. An efficient trial balances the two fractions with $r=\sqrt{q/(q+1)}$ and
$$
 x=\sqrt{(1+r)(t_u+(1+r)c_0^2)}-r c_0
$$
when $t_u>0$. Use $x=c_0$ for $t_u\le0$. The trials use projected Gram updates in the arm labels. Only the rational support is needed for validity.

### An optional increase from time exchange

For the ordered event with both active marks vacant and $k$ vacant opposite neighbors among the other three, let $p_k,r_k,d_k'$ be the masses of arm patterns $00,01,11$, using one order in $01$. Sum over all occupied letters in each nonzero slot. Let $M_k$ be the spatial occupancy at one end with both temporal arm inputs vacant. The earlier real insertion comparison, after summing all spectator arms, gives
$$
 E_*\ge h^2\eta_0\sum_k M_k,
 \qquad 0<\eta_0\le t'/t^2.
$$
Indeed the spatial response of the real trace at representation $S$ is $3\sqrt2(t+(t'/t)g_S)$, with $g_0=0$ and $g_S\ge1$ otherwise. Restoring the transfer factor $t^2$ and using $t\ge t_0$ proves the displayed inequality. The count event consists solely of parallel $x$-time faces and survives space-time exchange. Use the earlier binary support $M_k\ge -A p_k+L r_k-B d_k'$ at zero extra price on the two-end term, as implemented in **rotate29.py**. The physical nonnegative demands are lowered before substituting this possibly signed linear estimate.

## Two or more adjacent squares share the budget

For an ordered target $D=(d,a,b)$ in the 4-bit wing table choose a subset $J_D$ of the bits common to all three masks. A chosen face $i\in J_D$ sees the half label obtained by omitting its bit and using the other three positions in cyclic order. Its vacuum mass in (1) is $P_u=h^2W_0(d-i,a-i,b-i)$. Its image forces the three bits back on and the central edge into either fundamental. Put $k_u=k_D\ge0$ for chosen faces and zero for the others.

For a fixed $D$ work in the common four-wing state. The projector onto each real trace ray tensored with the identity on the other paths lies within the target with its prescribed spectator event. Across the common link its 18 equal Schmidt coefficients are $1/\sqrt{18}$, from the two orthogonal signs and the nine normalized path matrix entries for each. The norm of the product of two distinct lifted projectors is at most $1/18$ by contracting the central factor. The target event commutes with all these projectors. The block Gram bound therefore gives
$$
 \sum_{i\in J_D}Y_{i,u}\le
 \frac{17+|J_D|}{18}\,W_1(D).
$$
This argument applies when the paths are straight or bent. The extra lift to the far wings was used only for the reflection and has already been summed in this comparison. No joint choice of noncommuting measurements on different far wings is needed.

For each face $Y_*\le2m$, where $m$ is the probability of an exact unconditional $++++$ square. Thus summing (1) over all four faces leaves the measured inequality
$$
 8m+\sum_D k_D\,\frac{17+|J_D|}{18}W_1(D)
 \ \ge\ \sum_{i,u}(q_u-d_u)P_{i,u}
       +8\alpha h^2\eta_0\sum_k M_k.
$$
The implementation permits different signed Gram matrices for every face and opposite mask. It uses $t_0$ and $\eta_0$ rounded down on a $10^{-16}$ grid. It rounds each collected coefficient of left minus right upward on a $10^{-15}$ grid before integer normalization, since every probability is nonnegative.

### A price-free check on the total slack

There is a separate nonlinear consequence useful as a diagnostic. Let $\delta_u=(P_u-\sqrt{P_uY_u})_+$, where the positive part is taken after the far labels are summed. Then $E_u\le-\delta_u$ on the deficient labels by Cauchy. For $r_u\ge0$ supported there, reflection on the vector $\mathbf1+r$ gives
$$
 E_*\ge -2\sum_u r_uE_u-r^\top E r
      \ge 2\sum_u r_u\delta_u-\tfrac14\sum_u r_u^2Y_u.
$$
Indeed $E_{uv}\le\sqrt{P_{uv}Y_{uv}}-P_{uv}\le Y_{uv}/4$ entrywise. Use $2r_ur_v\le r_u^2+r_v^2$ and symmetry. Optimizing gives $E_*\ge4\sum\delta_u^2/Y_u$. The ordinary determinant after summing over $v$ also gives $Y_u-P_u-2E_u\ge\delta_u^2/P_u$.

Choose all common bits as $J_D$ for each target. Put $p_D=\sum_{i\in J_D}P_{i,u}$, $b_D=(17+|J_D|)W_1(D)/18$ and $\Delta_D=(p_D-\sqrt{p_Db_D})_+$. By Cauchy the sum of the deficiencies at this target is at least $\Delta_D$. A second Cauchy on each of the two sums of squares yields, with $p$ the unconditional vacuum square,
$$
 2m-h^2p\ge \tfrac14\sum_D \left(\frac{8\Delta_D^2}{b_D}
                                  +\frac{\Delta_D^2}{p_D}\right).
$$
Zero-over-zero terms are omitted. Positive deficiency at $b_D=0$ is impossible by the vector test with arbitrarily large coefficients. On the earlier assignment the available slack is below 0.006187 and the requirement is above 0.14717. This independent diagnostic uses the transverse and common-state conditions. The integer rows use (1).
