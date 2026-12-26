# Plaquette bounds for four-dimensional SU(3)

**Research draft for public review** · [Nine-page note](certificates/Lunars-SU3-Shared-Outputs.pdf) · [Verification guide](certificates/README.md) · [Analytic review](certificates/review/analytic/review.md)

Consider the isotropic Wilson measure on a periodic four-dimensional hypercube of even side $L\ge 4$. Use probability Haar measure and count each unoriented plaquette once. At $\beta=6$ the proposed finite-volume lower bound is

$$
u_L(6)=\mathbb E\!\left[\frac{\operatorname{Re}\operatorname{Tr} U_p}{3}\right]
> 0.47236974610408.
$$

The code verifies the finite arithmetic using integer and rational operations. Applying that arithmetic to the Wilson measure depends on the analytic transfer, reflection, representation and marginal arguments. **Those arguments are open for review.** The larger target $u_L(6)\ge 0.485445154978\ldots$ remains open.

## Reproduce the bound

Run these commands from the repository root with Python 3.11 or newer. The verifier uses the standard library and runs offline. Allow several minutes. Keep Python assertions enabled.

~~~sh
python3 -B certificates/run_checks.py --integrity-only
python3 -B certificates/run_checks.py
~~~

The first command checks the files against the certificate manifest. The second rebuilds five rounds of inequalities, verifies each weighted sum and its residual bound, and checks rational points against the corresponding constraints. It should finish with **PASS**. A log from a successful run is insufficient on its own.

For a second arithmetic reconstruction, a census of the conditional matrices and the earlier certificate replay, run the extended command on Linux.

~~~sh
python3 -B certificates/run_checks.py --independent --history
~~~

[What gets checked](REPRODUCING.md) describes the expected values, software requirements, error checks and limits of the independent reconstruction.

## Where the extra information comes from

A marked square can reach the same output event through different input representations. A lower bound that compares each input with that output separately can use the same probability twice. The [simultaneous comparison](certificates/review/analytic/simultaneous.md) counts each physical output once.

For a fixed exterior, write $p_{ij}$ for the probability of parallel marks $i,j$ with both transverse legs vacant. Use $P_{ij}$ when both legs carry the positive fundamental. The labels $0,+,-,H$ denote the vacuum, fundamental, conjugate fundamental and remaining representations. One consequence at coupling six is

$$
p_{0+}+p_{0-}\le 20\left(P_{+,0}+P_{+,-}+P_{+,H}\right).
$$

An earlier point passes every one of the 6,400 four-label matrix tests but violates this inequality on 11 exteriors. See [the exact test](certificates/simple.py) and page 4 of the note.

## What the relaxation can prove

Put $h(U)=\operatorname{Re}\operatorname{Tr}(U)/3$, $t=(\log\int e^{\beta h}\,\mathrm dU)'$ and $y=(u_L-t)/(t'/t)$. For the relaxation defined on page 9, the certificate and a separate feasible point imply

$$
0.32456816706871 < \inf y_{\rm rel} < 0.346704177054
< 72t^6 = 0.409721282008\ldots .
$$

The feasible point rules out deriving the full target from these constraints alone. It gives **no upper bound on the physical plaquette**. The next question is whether using both insertion signs together or choosing separate cap parameters by representation excludes that point.

## Review and context

This work was developed with AI assistance. The separate adversarial reviews used AI agents and share parts of the earlier model generator. The results have no external peer-review or proof-assistant certification. In particular, the final directed allocation argument postdates those reviews.

[Guo, Li, Yang and Zhu, *Bootstrapping SU(3) lattice Yang-Mills theory*, JHEP 12 (2025) 033](https://doi.org/10.1007/JHEP12(2025)033) give relevant plaquette bounds using a Wilson-loop bootstrap. This repository makes no claim of priority or improvement over their numerical bound. A comparison requires matching normalizations, volumes and the scope of each certificate.

Issues with a concrete analytic gap, a failing example or a reproducible discrepancy are welcome. For the first, please identify the equation and the orientation or label convention. For a failed replay, include the commit, Python version, command and first failing check.
