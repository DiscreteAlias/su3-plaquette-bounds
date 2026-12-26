# A spectator obstruction in the original Joint point

Use the notation and cut of Joint, pages 2 and 4. Write $+$ for $3$, $-$ for $\bar3$ and $H$ for degree at least two. Keep the mark $e$ oriented forward in each of its four squares. Every opposite $c_i$ is oriented backward along the cycle, including when it serves as a spectator. The histogram $H_{e,g}$ records all four opposite labels in order $(0,+,-,H)$ and includes the probability of the mark.

For each choice of inserted wing $i$, let $B_i$ prescribe two zeros and one minus among the other three opposites. Set
$$
s_i=\Pr(0,+,0,0; B_i),\qquad
t_{i,J}=\Pr(+,J,+,+;B_i)
$$
in the order $(e,c_i,a_i,b_i)$. The insertion is $\chi_3(ea_i c_i b_i)$. Thus it sends the three vacua to plus in their respective cyclic orientations and sends $+$ at $c_i$ to $-$ or $6$ by $3\otimes3=\bar3\oplus6$. No spectator changes. This explains why the spectator minus stays a minus in both target events.

## The directed estimate

Use the source projector $D_i$ for $s_i$. Across the two reflection planes perpendicular to the mark, the projected parallel faces are positive kernels, including a projected conjugate representation. Sum over the permitted spectator patterns. Both legs are vacant, so the two half weights match. The inserted crossing kernel $(\chi_3-3t)v$ has nonnegative Fourier coefficients. At degree zero this is equality. At degrees one through three it follows by the finite fusion check. For degree at least four write $w_{kl}$ for the multiplicity divided by $k!l!$ in $3^{\otimes k}\otimes\bar3^{\otimes l}$. Only $k=0,1$ can have $k-3t<0$. Pair each such term with $(k+2,l-1)$, whose weight is at least $l/((k+1)(k+2))$ times as large because $\bar3\subset 3\otimes3$. These disjoint pairs cover the deficits since $2(2-3t)>3t$ and $(3-3t)/2>3t-1$. This proves directed positivity, and reversing the crossing orientation conjugates the sectors.

Thus the real pairing for $T=K^{-1/2}M_{\chi_3}K^{1/2}D_i$ is at least $3t s_i$. Decompose $T$ by its output $J$ on $c_i$. The three vacant links have output factor $t^{-3}$ in squared norm. Integrating their product against Haar leaves a factor $1/3$ times the sum of the projected single-link squared matrix-entry norms on $c_i$. On input $3$ this sum is $d_J/3$ times the identity, by bi-invariance and the dimension of the Clebsch–Gordan projection. Including the remaining multiplier gives
$$
T_J^*T_J=t^{-3}v_J D_i,\qquad v_J=\frac{d_J t}{9\lambda_J}.
$$
The output of $T_J$ lies in the event for $t_{i,J}$. Cauchy–Schwarz on each pairing gives
$$
3t^{5/2}\sqrt{s_i}\le
\sqrt{v_- t_{i,-}}+\sqrt{v_6 t_{i,6}}.
$$
For $s_i=0$ the conclusion holds directly. Square with weights $1/3,2/3$. Since $v_-=1/3$ and $v_6=2t/(3\lambda_6)$, this yields
$$
.121 s_i\le 9t^5s_i\le t_{i,-}+(t/\lambda_6)t_{i,6}
\le t_{i,-}+3.108 t_{i,6}.
$$
The scalar inequalities use the exact tensor walk in mixed.py.

## Counting the distinguished wing

Start from $4\mu(0,+,0,0;2)$, the sum of the four source masses with exactly two vacant spectators. The remaining spectator may be $+$, $-$ or $H$. The unwanted $+$ has full histogram $(2,2,0,0)$ with two choices for the inserted plus. The unwanted $H$ has histogram $(2,1,0,1)$ with one choice. Dropping the vacant-leg requirements from those two unwanted contributions gives a lower bound on $\sum_i s_i$.

Dropping the target leg requirements gives $\sum_i t_{i,-}\le2H_{+,(2,0,2,0)}$ because either minus can be the distinguished output. Enlarging $6$ to $H$ gives $\sum_i t_{i,6}\le H_{+,(2,0,1,1)}$, since there is only one higher output. Therefore every extension satisfies
$$
.121\left(4\mu(0,+,0,0;2)-2H_{0,(2,2,0,0)}-H_{0,(2,1,0,1)}\right)
\le 2H_{+,(2,0,2,0)}+3.108H_{+,(2,0,1,1)} .
$$
No independence or full permutation symmetry of the wings is needed. The old point gives left side $0.01018685883288\ldots$ and right side $0.00040431854584\ldots$. This excludes the given histogram coordinates. Changing those coordinates while preserving coarser marginals is a separate feasibility question.

Run `python -B separator.py /path/to/old/joint` to check the exact comparison and scalar bounds.
