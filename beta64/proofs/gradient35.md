# Site reflection with matrix-valued plane factors

Use the same six outgoing temporal plaquettes at one link, the [vertex convention](layer19.md) and the site plane of the [existing factor test](../src/proved.py). A spatial site reflection exchanges the first two outgoing plaquettes. The four remaining ones lie in the plane and are fixed pointwise. The second plane on the periodic lattice is included. Write their holonomies in the common outgoing convention.

The [moment proof](../../pressure/moments.md) uses the squared norms of traceless matrices to establish pointwise bounds on a normalized trace. We keep the full matrix of their pairings. Given a fixed-plane holonomy $U$, write $z=x+iy=\operatorname{Tr}U/3$ and $U_0=U-zI$. With the Hilbert–Schmidt product $\operatorname{Tr}(AB^*)/3$ the Gram matrix $D$ of $(3U_0,3U_0^*)$ is

$$
 D=\begin{pmatrix}
 8-\chi_8 & 2\chi_6-4\chi_{\bar3}\\
 2\chi_{\bar6}-4\chi_3 & 8-\chi_8
 \end{pmatrix}.
$$

Indeed $\operatorname{Tr}(U^2)=(\operatorname{Tr}U)^2-2\overline{\operatorname{Tr}U}$ and $\chi_3^2=\chi_6+\chi_{\bar3}$. Compressing to the two unit vectors $(1,\pm1)/\sqrt2$ gives the scalar factors $9[(1-x)^2-3y^2]$ and $9[1+2x-3x^2+y^2]$. These are the signs + and - in the plans. The full D tests can also see the imaginary cross term.

At each of the four fixed plaquettes take one of D, +, -, the existing character Gram T of $(1,\chi_3,\chi_{\bar3})$, the constant V or the unmodified normalized Wilson weight I. Use their tensor product in the site-reflection form. More precisely, let $w=\sum\alpha_i\chi_i$ denote the normalized Wilson weight with $\alpha_0=1$, and let $q_i=\alpha_i\chi_i/w$ on the two off-plane holonomies, summed over each bin. For any real profile $(v_{i,a})$, with $a$ indexing the plane tensor product $H$, the test is

$$
 E\sum_{i,j,a,b}v_{i,a}v_{j,b}q_i(U_+)q_{\bar j}(U_-)
 \frac{H_{ab}}{\prod_{k=1}^4 w(U_k)}\ \ge0.
$$

To see this, fix the links on the site planes and divide the positive plane weight by those four positive weights. The integrals of the half functions and their reflected conjugates factor. The remaining quadratic form is nonnegative because $H$ is positive semidefinite pointwise. Integrate the plane links. Equivalently one can factor the matrices as sums of outer products before applying reflection. The conjugation on the opposite label is necessary. All these operations use a common positive measure. The individual $q_i$ need not be real or positive.

There is a local distinction from T. If $\chi_3=\chi_{\bar3}=6$ formally, the degree-two character rules give $\chi_6=\chi_{\bar6}=30$ and $\chi_8=35$. The scalar character Gram stays positive semidefinite but $8-\chi_8<0$. For example one may take a formal six-slot product table of identical probabilities proportional to $\alpha_i\chi_i$ through degree two and zero for the pooled tail. T evaluates to a positive rank-one Gram divided by the positive normalizer, V to its reciprocal and I to 1. The reflected pair also gives a positive rank-one matrix. The D test with first diagonal factor fails. This example addresses only those local Gram implications, with no claim of satisfying gauge constraints or the full lattice system.

## Integer rows

The [generator](../src/gradient35.py) expands the characters in each plane entry. I sums all seven labels without charge, V selects the trivial label. For each remaining factor divide the selected character coefficient by the corresponding $\alpha_i$. The four-plane expansion fits the six resolved labels per slot. The reflected labels and four fixed labels recover the existing vertex probabilities in their stored order, divided by the orbit sizes. Impossible label words vanish. Group equal denominator products within each orbit before interval evaluation, using upper endpoints for positive terms and lower endpoints for negative terms. The outward division at scale $10^{11}$ times the reciprocal of the maximum squared profile coefficient gives a weaker row because the orbit masses are nonnegative. Signed 64-bit arithmetic suffices for the integer tensor contraction before the interval operations. Each factor has coefficient absolute sum at most 16 at a fixed label, and $7^6 16^4 10^8<2^{63}$. The interval operations themselves use Python integers.

All 205 profiles were selected against a floating-point trial. They include 120 full D profiles and 85 sign compressions. Exactly 38 of the resulting rows are negative on the earlier archived rational assignment near 0.50295197378. A violation on the floating-point trial alone has no certification role.
