# Resolved output comparisons

## A stronger leg comparison

Fix the event on the six exterior links. In transfer notation set $Z=\operatorname{Tr}(HK)$, $X_{\rm tr}=H^{1/2}K^{1/2}/\sqrt Z$. Let $E_{ij}$ project onto this event, with vacant marks and exact cyclic leg inputs $i,j$. Let $F_f$ project onto the same event with two positive fundamental marks and ordered output legs $f=(A,B)$. Use $M$ for multiplication by the fundamental character around $eacb$. Set
$$
 p_{ij}=\|X_{\rm tr}E_{ij}\|^2,\quad P=(p_{ij}),\quad
 T_{ij,f}=\sqrt{\frac{\lambda_i\lambda_j}{t^2\lambda_A\lambda_B}}\,
 X_{\rm tr} E_{ij}M^*F_f,\qquad
 A_{ij}=\sum_f\operatorname{Re}\langle T_{ij,f},X_{\rm tr}\rangle.
$$
The norm is Hilbert–Schmidt. The ratio cancels the $K^{1/2}$ eigenvalue change. Cyclic trace and completeness on the output range give $A_{ij}=Z^{-1}\operatorname{Re}\operatorname{Tr}(HM E_{ij}K)$. This identity uses all reachable outputs.

Reflect through the two $x$ bond planes. After the standard gauge average and fixing the crossing links, each prescribed exterior temporal face contributes a positive kernel $d_R\lambda_R\chi_R(uv^{-1})$ or its conjugate. This holds at a fixed sign. A joint event is a nonnegative sum of products of these kernels. The marks are vacant. Reflection reverses the cyclic orientation on a leg, so the leg projectors divided by the original positive face weights on opposite halves are reflected conjugates. Arbitrary linear combinations therefore give $P\succeq0$. Applying the same argument with the inserted crossing kernel $(\chi_3-3t)v$, where $v$ is the normalized Wilson weight, gives
$$
 A-3tP\succeq0.
$$
Here nonnegative character coefficients of the directed kernel are crucial. The low-degree interval calculation and high-degree pairing argument appear in `review22proof/audit.md`. No entrywise lower bound on $A_{ij}$ for unequal labels follows. No sign is assigned to individual output summands.

Each of the two vacant links supplies one Haar factor $1/3$. The remaining leg contraction commutes with both translations, so it vanishes between different irreducibles. On input $i$ its trace is $d_id_A$ by fundamental multiplicity one and the two normalized Clebsch–Gordan sums. The scalar is therefore $d_A/d_i$. The two contractions yield
$$
 \|T_{ij,f}\|^2=p_{ij}w_{iA}w_{jB}/t^2.
$$
Trials at fixed output are orthogonal for distinct ordered inputs. Different fine outputs have orthogonal right projections. Bessel's inequality followed by Cauchy–Schwarz within each bin now gives signed real amplitudes
$$
 r_{ij,Q}=t\sum_{f\in Q}\operatorname{Re}\langle T_{ij,f},X_{\rm tr}\rangle,\quad
 r_{ij,Q}^2\le p_{ij}W_{ij,Q}a_{ij,Q},\quad
 \sum_{ij}a_{ij,Q}\le m_Q,\quad
 \operatorname{sym}\sum_Q r_Q\succeq\theta P,\qquad \theta=3t^2 ,
$$
with nonnegative allocations. Its diagonal yields the requested matched-leg conditions.

**Limit of the orthogonality argument.** In a joint trial over both geometries the vacuum source at the all-positive bin is duplicated. Also, the two double-adjoint inputs have the same all-adjoint vertex type in a multiplicity-one output space. The reviewer computes overlapping isometric images there. One cannot add their uses of the capacity as if they were orthogonal. The checks here keep the two families separate.

### Exact dual and classification

Eliminating allocations gives the compact ellipsoids
$\sum_{ij}r_{ij,Q}^2/(p_{ij}W_{ij,Q})\le m_Q$, forcing zero amplitudes on zero axes. Their symmetrized sum must intersect $\theta P+\mathrm{PSD}$. Separation uses a real symmetric $G\succeq0$ because the latter set contains its PSD recession cone. Hence feasibility is equivalent to
$$
 C(G)=\sum_Q\sqrt{\sum_{ij}B_{ijQ}G_{ij}^2}\ \ge\ \theta\langle P,G\rangle,\qquad
 B_{ijQ}=p_{ij}W_{ij,Q}m_Q,\qquad G\succeq0 .
$$
Equivalently for all such $G$ and $c_Q>0$,
$$
 \sum_Q c_Qm_Q\ \ge\
 \sum_{ij}p_{ij}\left(6t^2G_{ij}-G_{ij}^2\sum_Q W_{ij,Q}/c_Q\right).
$$
Indeed minimizing the sum of each cost term and reciprocal term gives twice the corresponding support, with limits for zero factors.

The checker uses integer Gram factors $G=VV^\top$ and positive costs to reject groups. For negative entries of $G$ the linear term uses the upper endpoint of $t$. Every subtracted quadratic term uses the upper endpoint of $W$. To verify feasibility use signed multiples $x_{ijQ}/10^{14}$ of the downward root of $B_{ijQ}$, computed in unnormalized mass units at scale $10^{22}$. The sum of squared multiples in each output is at most one. This constructs a specific signed vector inside the ellipsoid even when some multiples are negative. The checker proves positivity of $P$ and the symmetrized slack at the upper endpoint of $\theta$ by integer elimination.

## Sharing a resolved output among exterior events

The $J$ and $R$ tests allow a different composition of the high label at each exterior event. But the total mass of a specific high label at fixed vacancy counts must equal its $Y$ mass. This gives an additional necessary comparison using only the existing columns.

Fix counts $k,l$ and one resolution $J$ or $R$. Let $r$ run over all exterior pairs at those counts. Take a low source $s=(i,j)$ with $i,j\in\{0,+,-\}$ for marks, or $i=j$ for legs. For this insertion
$$
 0\mapsto 3,\qquad 3\mapsto\bar3,6,\qquad \bar3\mapsto 0,8.
$$
Thus for the fixed source the ordered fine outputs map injectively into the four-class output bins. Pick an output $f$ involving at least one high label. Write $\pi$ for coarsening, $m_{r,\pi(f')}$ for an observable coarse mass and $Y_f(k,l)$ for the resolved mass with the two inserted positive labels on the opposite pair. Then
$$
 \boxed{\quad
 \sum_r \frac{\bigl(\theta\sqrt{p_{r,s}}-
     \sum_{f'\ne f}\sqrt{W_{sf'}m_{r,\pi(f')}}\bigr)_+^2}{W_{sf}}
 \ \le\ Y_f(k,l).\quad}
$$
Indeed, in each disjoint event give the source every other reachable output at its full coarse mass. Any remaining demand must use at least the displayed amount of the specific output $f$. Summing its true mass over the partition gives exactly $Y_f(k,l)$. This argument uses no alignment assumption between the two different exterior partitions.

For any chosen subset of events and positive costs on their other outputs, Cauchy–Schwarz gives the linear form
$$
 Y_f(k,l)+\sum_{r,f'\ne f} c_{rf'}m_{r,\pi(f')}
 \ \ge\
 \sum_r \frac{9t^4p_{r,s}}{W_{sf}+\sum_{f'\ne f}W_{sf'}/c_{rf'}} .
$$
Here both sums use the chosen events. This follows by giving the selected output cost one, then summing its event charges. Optimizing over costs or omitting an event with zero residual recovers the nonlinear comparison, allowing limits. To see this for one event with positive residual $d$, take $c_{rf'}=d\sqrt{W_{sf'}/m_{r,\pi(f')}}/W_{sf}$ for positive masses. Zero masses use the corresponding limit.
