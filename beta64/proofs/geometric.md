# Directed geometric mean of the SU(3) Wilson spectrum

Use $x=16/15$, $C_S=[\chi_S]\exp(x(\chi_3+\chi_{\bar3}))$, $\lambda_S=C_S/(d_S C_0)$, $t=\lambda_3$. For $S=(p,q)$ put $h=p+q$ and
$$
 R_1=(p-1,q),\quad R_2=(p+1,q-1),\quad R_3=(p,q+1).
$$
Omit inadmissible neighbors, namely negative entries. Write $D_j=d_{R_j}/d_S$ where $d_S=(p+1)(q+1)(h+2)/2$. Thus $D_1+D_2+D_3=3$, with absent weights zero. I obtain
$$
 \boxed{g(S)=\prod_j\left(\frac{\lambda_{R_j}}{\lambda_S}\right)^{D_j/3}
 \ge t.}
$$
The singlet is sharp. In fact $g(S)>.448>t$ away from the singlet. Interchanging the two Dynkin coordinates conjugates all labels and proves the same assertion for insertion of the other sign. The proof below includes conservative arithmetic margins and a separate tail check for the four retained single-crossing spectra used in the prior bound.

## 1. Finite heights

[check28.py](check28.py) computes through height 400 to test all source heights below 400. It uses fusion walks with the six steps $\pm(1,0),\pm(0,1),\pm(1,-1)$ in the nonnegative quadrant. At order $k$, multiply the previous neighboring sum by $x/k$ and round down on the grid $2^{-3072}$. Keep only heights at most $\min(k,400+670-k)$, since paths outside this set cannot contribute at an allowed order and endpoint. An error of one unit at step $j$ propagates by at most $(6x)^{k-j}j!/k!$. The error at a fixed order is bounded by $e^{6x}<2187$ grid units, and the total error through order 670 by $670\cdot2187$. The omitted tail in unscaled units is bounded by $(6x)^{671}/(671!(1-6x/672))$. These bounds include all labels.

Using the lower endpoint for the numerator and upper endpoint for the denominator, round each spectral ratio down to $m_j/2^{48}$. The integer $\ell_j=\lfloor\log_2 m_j^{16}\rfloor-768$ is computed by bit length. For all 80,199 nontrivial sources the code checks
$$
 \sum_j d_{R_j}\ell_j\ge-18\cdot3d_S.
$$
This gives $g(S)\ge2^{-18/16}>.448$. The same computation gives $.44783821884081799<t<.44783821884081800$. At $S=0$ the identity $g(0)=t$ is exact.

## 2. Lifted walks and coefficient bounds

Assume $h\ge400$. Lift the quadrant walks to strict triples of integers starting at $(2,1,0)$ with unit steps of either sign in a single coordinate. The successive gaps minus one are the two Dynkin labels. This map of paths is bijective since the six possible steps give six different changes in the gaps. The endpoints above $(p,q)$ are
$$
 (p+n+2,n+1,n-q),\qquad n\in\mathbb Z.
$$
Denote their weighted counts by $c_n(S)$, with weight $x^k/k!$ per path of length $k$. Then $C_S=\sum_n c_n(S)$. For $-p\le n\le q$ put $A=p+n$, $C=q-n$, $B=|n|$. Thus $A+C=h$. The symbol $C$ without a subscript here is a coordinate.

For $n\ge0$ define
$$
 f_n(S)=\frac{(p+1)x^{p+q+n}}{(A+1)!\,n!\,C!}.
$$
For $n<0$ take the same expression with $p,q$ and $A,C$ interchanged and $-n$ replacing $n$. This corresponds to reversing and negating the lifted triple and restoring the start by adding 2. Write $F=\sum_{-p\le n\le q} f_n(S)$.

We will use the uniform bounds
$$
 1+\frac{x^2}{B+1}\ \le\ \frac{c_n(S)}{f_n(S)}
 \ \le\ \exp\left[x^2\left(\frac1{A+1}+\frac1{B+1}+\frac1{C+1}\right)\right].
 \tag{1}
$$
At $B=0$ the middle-coordinate exponential factor on the right can be replaced by $I_0=\sum_{m\ge0}x^{2m}/(m!)^2$.

To prove this for $n\ge0$, put $I_k=\sum_{m\ge0}x^{|k|+2m}/(m!(|k|+m)!)$. The reflection principle gives
$$
 c_n(S)=\det\begin{pmatrix}
 I_A&I_{A+1}&I_{A+2}\\
 I_{B-1}&I_B&I_{B+1}\\
 I_{C+2}&I_{C+1}&I_C
 \end{pmatrix}.
$$
Indeed unrestricted walks give products of the one-coordinate exponential series, with multinomial interleavings absorbed by the factorial. In the signed sum over permuted starts, paths hitting equality cancel by swapping the two histories up to their first collision. This also gives the upper bound $I_C\Delta$ by dropping the collision restriction with the third coordinate, where $\Delta=I_A I_B-I_{A+1}I_{B-1}$.

By multiplying the series and using the binomial convolution the coefficient of $x^{A+B+2m}$ in $\Delta$ is
$$
 \frac{(A-B+1)(A+B+2m)!}{m!(A+m+1)!(B+m)!(A+B+m)!}.
$$
For $m\ge1$ the ratio to the preceding coefficient times $m$ is
$$
 \frac{(A+B+2m)(A+B+2m-1)}{(A+B+m)(A+m+1)(B+m)}
 \le\frac1{A+1}+\frac1{B+1}.
$$
For example, decrease $A+m+1$ in the denominator to $A+m$. With $s=A+B+2$, $u=(A+1)(B+1)$, $j=m-1$, the cleared difference is $j[(s-1)s^2-(3s-2)u]+j^2[s(2s-1)-4u]+j^3 s\ge0$ since $4u\le s^2$ and $s\ge2$. Applying the analogous immediate bound to $I_C$ proves the upper estimate in (1). For $n=0$ drop both collision restrictions to obtain $I_A I_0 I_C$ with the same leading term.

The determinant starts at $f_n$. Relative to that term, at two steps more the coefficient multiplying $x^2$ is
$$
 b+(1-b)/(C+1),\qquad b=\frac{A+B+2}{(A+2)(B+1)}.
$$
Indeed the $I_C\Delta$ part gives $b+1/(C+1)$ and the minor with $I_{C+1}$ subtracts $b/(C+1)$. The third minor starts at four steps more. Since $1/(B+1)\le b\le1$ and all remaining walk counts are nonnegative, the lower estimate follows. Conjugation handles the other shifts.

## 3. Keeping most of the denominator

Call a shift good when
$$
 A,C\ge8,\qquad n>0\ \Longrightarrow\ n^2\le(12/5)C,\qquad
 n<0\ \Longrightarrow\ n^2\le(12/5)A .
$$
We use the bound
$$
 \sum_{\text{bad }n} c_n(S)<.024 F\le.024 C_S .
 \tag{2}
$$
Here and below [tail28.py](tail28.py) checks the scalar thresholds by rational arithmetic.

First consider $0\le A<8$. As $A$ advances by one, the ratio $f_{n+1}/f_n$ for $n\ge0$ is $xC/((n+1)(A+2))$. For $n<0$ it is $(-n)(C+1)/(x(A+1))$. Both are at least
$$
 r_A=\frac{x(400-A)}{(A+1)(A+2)}\qquad(0\le A<19).
$$
Put $b_0=1$, $b_{a+1}=r_a b_a$ and $m=\sum_{a=0}^7b_a$. The sum of the first eight leading terms is at most $mF/b_{19}$ by comparison to the term at $A=19$. The multiplier in (1) is at most $e^{3x^2}<31$.

For shifts $n=q+k$, $k\ge1$, dropping all collision restrictions gives a bound by $I_{h+k}I_{q+k}I_k$. Relative to $f_q$ their sum is at most
$$
 31\frac{h+1}{p+1}\sum_{k\ge1}\frac{(x^3/((h+1)(q+1)))^k}{k!}
 \ \le\ 31 x^3 e^{x^3/(h+1)}<40 .
$$
The first endpoint term satisfies $f_q\le F/b_{19}$ by the reflected comparison. Combining the two estimates and their conjugates gives at most $2(31m+40)F/b_{19}<.0043 F$ in the two end regions, including all shifts outside $[-p,q]$.

For the remaining bad positive shifts write $\gamma=12/5$. Now $n\ge5$, $C<n^2/\gamma$, $A\ge\max(n,400-n^2/\gamma)$. The ratio to the term at $n-\min(n,10)$ is
$$
 \prod_{j=0}^{\min(n,10)-1}\frac{x(C+j+1)}{(n-j)(A-j+1)}.
$$
For $5\le n<10$ the corresponding upper bounds sum to less than $10^{-8}$. For $10\le n\le30$ each upper bound is below $.007$. For $n\ge31$ use instead the product over $0\le j<10$ of
$$
 \frac{x(1/\gamma+(j+1)/31^2)}
 {(1-j/31)(1-\max(0,j-1)/31)} .
$$
This product is also below $.007$. The shift $n\mapsto n-10$ for $n\ge10$ is injective. Since $A,C\ge8$ and $A+C\ge400$, the sum of their reciprocal increments is at most $1/9+1/393$ by convexity. Thus (1) costs at most $e^{x^2(1/9+1/393+1/6)}<1.4$. Including negative shifts, the remaining loss is below $2\cdot1.4(.007+10^{-8})F$. This proves (2).

## 4. Comparing neighboring spectra

For a good $n$, the same shift lies in the leading range of every admissible $R_j$. Applying the lower side of (1) to the neighbor and the upper side to the source gives
$$
 \frac{c_n(R_j)}{c_n(S)}\ \ge b_*\,\frac{f_n(R_j)}{f_n(S)},\qquad
 b_*=.85\exp[-x^2(1/9+1/393)]>.746 .
 \tag{3}
$$
For $B\ge1$, use $(1+x^2/(B+1))e^{-x^2/(B+1)}\ge(1+x^2/2)e^{-x^2/2}>.85$. For $B=0$, use $(1+x^2)/I_0>.85$.

Write $u_j=f_n(R_j)/(D_j f_n(S))$. Direct factorial cancellation gives the following expressions for present terms.
$$
\begin{array}{c|cc}
 & n\ge0 & n<0\\ \hline
 u_1&\dfrac{A+1}{x}\dfrac{h+2}{h+1}
 &\dfrac{A}{x}\dfrac{p+1}{p}\dfrac{h+2}{h+1}\$$4pt]
 u_2&\dfrac{C}{A+2}\dfrac{q+1}{q}
 &\dfrac{C+1}{A+1}\dfrac{p+1}{p+2}\$$4pt]
 u_3&\dfrac{x}{C+1}\dfrac{q+1}{q+2}\dfrac{h+2}{h+3}
 &\dfrac{x}{C+2}\dfrac{h+2}{h+3}
\end{array}
$$
The respective lower bounds are $v_1=A/x$, $v_2=C/(A+2)$ and $v_3=x(h+2)/((C+2)(h+3))$. They are positive even if an exponent vanishes. From $D_1\le1$, $D_3\ge1$ and $\sum D_j=3$ we get
$$
 \prod_j u_j^{D_j}\ \ge\ v_1 v_2 v_3
 \exp[-(1-D_1)\ell_A-(D_3-1)\ell_C],
$$
where $\ell_A=2\max(0,\log((A+1)/\sqrt C))$ and $\ell_C=2\max(0,\log((C+1)/\sqrt A))$. Indeed $\ell_A,\ell_C$ bound the positive parts of $\log(v_1/v_2),\log(v_2/v_3)$, using $x\ge(h+3)/(h+2)$.

By the dimension formula $1-D_1\le1/(p+1)+1/(h+2)$ and $D_3-1\le1/(q+1)+2/(h+2)$. Suppose $p\ge h/2$. Then $\ell_A/(p+1)\le4\log(h+1)/(h+2)$. Good shifts ensure $A\ge h/2-\sqrt{\gamma h}\ge.4 h\ge160$ and $C\le q+\sqrt{\gamma A}$. Hence
$$
 \frac{\ell_C}{q+1}\le \log\gamma+\frac{2}{\sqrt{\gamma A}} .
$$
If $q\ge h/2$ use the same bounds with $A,C$ exchanged. The total logarithmic loss is at most $\log\gamma+2/\sqrt{160\gamma}+10\log(h+1)/(h+2)<1.13$. The base product is at least $(8/10)(200/202)(402/403)$ since one coordinate is at least 200. Therefore
$$
 \left(\prod_j u_j^{D_j}\right)^{1/3}>.634.
$$
Apply Hölder with weights $D_j/3$ on the good shifts and then use (2) and (3). This proves
$$
 g(S)\ge\sum_{n\ \mathrm{good}}\frac{c_n(S)}{C_S}
  \prod_j\left(\frac{c_n(R_j)}{D_j c_n(S)}\right)^{D_j/3}
 > (1-.024)\cdot.746\cdot.634>.46 .
$$
This completes the directed bound. The inequality is insensitive to multiplicative rescaling of all $C_S$ by the same partition function.

## 5. Remaining high modes of the retained tests

Use the notation of Section 3 of [the audit](slab.md). Let $a=\sum C_{R_j}/C_S$. For $h\ge400$, in every tensor monomial with $k$ fundamental and $l$ conjugate copies contributing to $C_S$ we have $k+l\ge h$. Their mean $k$ equals $xa$ by differentiating the fundamental coupling alone. For $0\le k<10$ assign the partner $(20-k,l-10+k)$, replacing $10-k$ conjugate factors by $2(10-k)$ fundamental factors. Since $\bar3\subset3\otimes3$, the multiplicity does not decrease. The partners are distinct, all with $k'>10$. The ratio of partner coefficient to original is at least
$$
 x^{10-k}\frac{(400-k)!\,k!}{390!(20-k)!}>1
$$
for all ten cases. Each pair has mean at least ten and the rest have $k\ge10$. Thus $t a\ge10t/x>4.19$.

For the octet each retained weight is at least $1-2(h+2)/(3(h+1))$ since $D_j\ge(h+1)/(2(h+2))$ on a present neighbor. This proves the octet bound, even compared with $8\lambda_8/3$. The affine singlet bound follows already from $.05\,ta$. 

For the sextet let $c=(h+2,q+1,0)$ index shifted lengths, and let $i$ be a valid added box for the fundamental coupling. The partial transpose values obey
$$
 \pi_j/D_j=\frac{1}{1+c_i-c_j}.
$$
For clarity, set $z_i=c_i-1-(\sum c_k)/3$ so $\sum z_i=-3$. The eigenvalues $x_j,y$ of the audit in units of six are $-6-3z_j,3z_i$. Interpolating the degree-two Lagrange polynomial for the $j$th spectral projector, including formal nodes for absent labels, gives numerator $(z_k-z_i+2)(z_l-z_i+2)+3z_i$ over denominator $(z_k-z_j)(z_l-z_j)$, with $k,l\ne j$. Using $\sum z_i=-3$ and $D_j=\prod_{k\ne j}(1-1/(c_j-c_k))$ gives the formula. An absent spectral branch contributes zero. A zero denominator in the simplified formula would require $c_j=c_i+1$, making the addition at $i$ inadmissible.

The sextet weights $(1+\pi_j/D_j)/2$ lie in $[0,1]$, with any nonzero weight at least $1/4$. The affine alternating comparison follows already from $.06\,ta$. For the sextet a zero needs $c_j-c_i=2$, so the only high cases are $p=1,i=2$ and $q=1,i=3$.

When $p=1$ every good shift has $n>0$, $A\le1+\sqrt{\gamma h}\le h/10$, $C\ge.9h$. The retained term $j=2$ has $f_n(R_2)/f_n(S)=3C/(2(A+2))\ge12$. When $q=1$ good shifts have $n<0$, $A\ge.9h$ and the retained $j=1$ term has $f_n(R_1)/f_n(S)=A/x>12$. In either case the single nonzero term gives a lower bound $(1-.024)b_*\,12t/4>.308$ after summing shifts. This is larger than $2\lambda_6$. All remaining sextet modes are bounded below by $ta/4$. These arguments supply the tail for every orientation via conjugation.
