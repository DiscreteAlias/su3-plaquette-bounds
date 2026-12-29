# A pressure comparison from the temporal spectrum

Let $p_L(b)=(6L^4)^{-1}\log Z_L(b)$ with probability Haar measure and **unnormalized** weights $\exp(bh)$ where $h=\operatorname{Re}\operatorname{Tr}(U)/3$. On the isotropic periodic four-dimensional lattice with even side $L\ge4$ put $u_L(b)=p_L'(b)$. The comparison proved here is

$$
p_L(6.4)-p_L(6)\ \ge\ \frac{A+(B+0.4)u_L(6)}{2},
\qquad A=0.0140566250707770,\quad B=0.3788135617061990.
$$

Inserting the [conditional certificate at six](../beta6/README.md) gives a strict lower bound of **0.19137815522468** for the increment. This exceeds the convexity bound $0.4\times 0.47341199936331=0.189364799745324$. Neither implication reaches the desired 0.211108. A sufficient input in the new comparison would be $u_L(6)\ge0.52407841234179$.

The pressure goal suffices for the plaquette target because $p_L''(b)$ is the variance of the summed plaquette divided by $6L^4$. Thus $u_L(6.4)\ge (p_L(6.4)-p_L(6))/0.4$. The result here gives no improvement of the separate lower certificate at 6.4.

## The spectral inequality

For an irreducible label $r=(a,b)$ of dimension $d_r$, let $c_r(t)$ be the character coefficient of $\exp(th)$. Write

$$
m_r=c_r'(6)/c_r(6),\qquad
q_r=\log(c_r(6.4)/c_r(6)).
$$

Then $q_r\ge A+B m_r$ for every label. Indeed $c_r(t)$ is the sum over orders $j$ of the nonnegative multiplicities of $r$ in $(3\oplus\bar3)^{\otimes j}$ times $(t/6)^j/j!$. Every label occurs, and $j\ge a+b$ for every nonzero term. Normalizing at $t=6$ gives a random order $J$ with mean $6m_r$. By Jensen,

$$
q_r=\log E[(16/15)^J]\ge6m_r\log(16/15).
$$

For $a+b\ge11$ the check $(6\log(16/15)-B)\cdot 11/6>A$ suffices. The remaining 66 labels use the fundamental and conjugate tensor rules. They give the six possible shifts in [pressure.py](pressure.py) and $6c'_r=\sum_{s\sim r} c_s$. The sum of the multiplicities at order $j$ weighted by the dimensions is $6^j$. Thus the omitted part of any coefficient after order 54 is bounded by $t^{55}/(55!(1-t/56))$. A positive partial series for $2\operatorname{atanh}((x-1)/(x+1))$ gives rational lower bounds on the logarithms for $x\ge 1$. Run `python3 -I -B -S pressure.py` in this directory. The script checks the spectral and final arithmetic, treating the independently checked bound at six as an input.

## Transfer comparison

On the gauge-invariant spatial slice there are $M=3L^3$ links and $M$ spatial faces. Let $S$ multiply by the sum of the spatial $h$ values and $V_t=\exp(tS)$. Write $K_t$ for the tensor product of single-link convolutions by $\exp(th)$ restricted to the gauge-invariant subspace. Its single-link eigenvalues are $c_r(t)/d_r$. The constant normalization matters in the pressure. Haar integration of temporal links implements the site gauge average between slices, which commutes with both operators. This gives

$$
Z_L(t)=\operatorname{Tr}(V_t^{1/2}K_tV_t^{1/2})^L
=\|V_t^{1/2}K_t^{1/2}\|_{2L}^{2L},
$$

with the Schatten norm. $V_t$ is bounded on each finite lattice and $K_t$ is positive trace class by $\sum_r d_r c_r(t)=e^t$. The derivative of $K_t$ exists in trace norm for $t>0$ by absolute local convergence of the same tensor series with dimension weights.

Use $t_0=6$, $t_1=6.4$ and $d=t_1-t_0$. For bounded $D_N$ diagonal in the joint link labels with eigenvalues $\sum_e \min(q_{r_e},N)$, define

$$
F_N(x)=2L\log\big\|e^{(t_0+dx)S/2}K_{t_0}^{1/2}e^{xD_N/2}\big\|_{2L},\qquad 0\le x\le 1.
$$

This function is convex. On a vertical line in the complex strip the imaginary parts multiply the operator on the left and right by unitaries. Apply the scalar three-lines lemma against any unit dual-norm functional and take the supremum, on any substrip. The analytic family is bounded there since $S,D_N$ are bounded. This argument requires no commutation between $S$ and the convolutions.

At $x=0$ we obtain $\log Z_L(t_0)$. At $x=1$, $K_{t_0}e^{D_N}\le K_{t_1}$ by the eigenvalue formula. Conjugation by $V_{t_1}^{1/2}$ preserves this order and the ordered eigenvalues are monotone, giving $F_N(1)\le\log Z_L(t_1)$. Consequently the log partition difference is at least $F_N'(0)$.

To compute the tangent, let $T=V_{t_0}^{1/2}K_{t_0}V_{t_0}^{1/2}$, $H=V_{t_0}^{1/2}T^{L-1}V_{t_0}^{1/2}$ and $R=K_{t_0}^{1/2}H K_{t_0}^{1/2}/Z_L(t_0)$. This positive trace-one state gives a probability law on link labels by the diagonal projections. Denote its expectation, also averaged over a uniform spatial link, by $E_*$. Differentiating the trace yields

$$
F_N'(0)=LM\left(d u_L(6)+E_*\min(q_r,N)\right).
$$

The first term uses spatial plaquette isotropy. Differentiating the physical temporal coupling alone at six gives $LM E_*m_r=LM u_L(6)$ by temporal plaquette isotropy. Indeed the diagonal derivative of $K_{t_0}$ multiplies each eigenvalue by $\sum_e m_{r_e}$, with a convergent trace by the derivative estimate above.

All $q_r$ are positive, so monotone convergence removes $N$. Dividing by $6L^4=2LM$ yields

$$
p_L(6.4)-p_L(6)\ge\tfrac12(0.4u_L(6)+E_*q_r),
$$

which proves the claimed estimate by the spectral inequality. No thermodynamic limit or smoothness assumption on its pressure is needed.
