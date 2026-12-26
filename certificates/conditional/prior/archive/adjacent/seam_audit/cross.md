# A reflection coupling two adjacent marks

Write the square in cyclic order $e,a,c,b$ and keep the model coordinates $\mu(e,c,a,b;k)$. Fix $a,b$ as any two prescribed labels. Let $K$ count vacant parallel spectators on the $e$ side and $K'$ count those on the $c$ side. Each count omits the other mark.

Take the parallel direction to be $x$ and put the two parallel links at $y=0,1$. Reflect by $y\mapsto1-y$ on the torus. The other three parallel links at transverse coordinates $(y,z)=(-1,0),(0,1),(0,-1)$ lie on the $e$ side. Their mirrors lie on the $c$ side even at side length four. All projected temporal faces involved in $K$ are therefore in the first open half, with the faces for $K'$ in the second.

The legs $a,b$ cross the reflecting plane. Their projected temporal kernels are positive operators by their nonnegative character coefficients. No equality of their labels is required. The half function for each fixed label on the $e$ side is its projected face weight divided by the strictly positive original Wilson weight. Reflection preserves $+x$ but the cyclic orientation at $c$ is $-x$. This reversal cancels complex conjugation of the reflected half function, so $e=+$ reflects to $c=+$ in cyclic labels. The count is unchanged by conjugation. Reflection with charge conjugation also preserves each crossing leg label, because reflection reverses the leg.

Consequently every real function $f$ satisfies
$$
\mathbb E[\mathbf 1_{a,b} f(e,K)f(c,K')]\ge0.
$$
Here $\mathbf 1_{a,b}$ fixes the prescribed legs. The expectation is symmetric under $(e,K)\leftrightarrow(c,K')$.

For labels $i,j$ and real $s_0,\ldots,s_3$ choose $f(d,k)=\mathbf 1_{d=j}-s_k\mathbf 1_{d=i}$. On the event $e=c=i$ bound $s_Ks_{K'}\le (s_K^2+s_{K'}^2)/2$. This gives
$$
\sum_k\left[\mu(j,j,a,b;k)+s_k^2\mu(i,i,a,b;k)-2s_k\mu(i,j,a,b;k)\right]\ge0.
$$
Take $a=i=+$, $b=j=0$, $s_2=12$ and all other $s_k=0$. The original Joint point would require
$$
0.04705794364906\ldots
=\sum_k\mu(0,0,+,0;k)+144\mu(+,+,+,0;2)
\ \ge\ 24\mu(+,0,+,0;2)=0.14639783322111\ldots .
$$
The test excludes the old square coordinates themselves. Changing the histogram or binary extension cannot fix this violation. Run `python -B cross.py /path/to/old/joint` to verify the exact arithmetic.
