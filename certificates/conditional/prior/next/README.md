# Testing the next SU(3) plaquette constraints

The accompanying six-page research note gives the mathematical derivation and scope. Run from the extracted directory with Python 3.11 or later, with assertions enabled.

~~~sh
python3 -B replay.py
~~~

All checks use only the standard library. The replay reconstructs the two sparse models in a temporary directory, verifies both exact examples, checks all exported coefficients against the bundle, and runs the short scalar proof. Solver discovery is separate from verification. To regenerate the tables in a new directory while keeping them, run these commands.

~~~sh
python3 -B wing.py --export fresh
python3 -B blocks.py fresh --export
python3 -B bridge.py fresh
~~~

## What has actually been established

The rational scalar certificate gives q > 0.19632575 and u_L(6) > 0.45267790 under the transfer and cube reflection arguments in the note. The small-model separation concerns the stated scalar tests. None of the three illustrative tables is asserted to be a Wilson ensemble. The previous audited strongest large-program bound is 0.47097985. The full target 0.485445154978… remains open. The original Signed matrix and witness archive were unavailable for this run. This package requires no confidential source data and contains no reconstructed large-program dual. Numerical effects within the old optimization have not been tested. These additions have not received independent review.

## Adding the rows to the earlier problem

1. Use the earlier ordered square map to supply `mu(e,c,a,b,k)` to `linkrows.rows(mu)`. Link order is mark, opposite, two legs in cyclic orientation, and k is the vacancy count on the other three opposite links. Each returned dictionary maps column indices to primitive integers and uses the convention row times vector ≥ 0. All 224 rows reuse existing variables. The callback must return the index representing the probability of one specified ordered event. It may identify events related by exact symmetry. The synthetic test has 2,888 representatives. k sums out in these rows.
2. Use `bridge.direct(keys)` for the two new event inclusions without new variables. The map keys is keyed by ('cnt',g) and ('J',(e,c,a,b,g,h)) with the conventions below. The two direct inequalities are implied by the compact and positional extensions.
3. Choose either the 1,060-column compact extension or the stronger 4,422-column position extension. Call `bridge.extension(keys, Path("sparse"), model="position", wing_index=wk)`. It returns (new_keys, equality_rows, inequality_rows). Append new nonnegative variables after the old columns in that exact order. All equations have right side zero and all inequalities have lower side zero. Recompute row indices for any new dual. The masses are nonnegative and sum to P(mark vacant) ≤ 1 by the cnt equations. For a rigorous residual charge verify that cap with the archived normalizations.
4. The callback wk takes the lexicographically least four-triple binary word under transverse dihedral symmetries and simultaneous leg exchange. It must return the old W index for its full orbit mass with vacant mark. If no callback is supplied the W equations are omitted. The 625 compact equations already use both the signed central J table and the histogram and count laws. The 1,003 positional equations include 378 W rows with a callback. They describe the stated projected interfaces. They do not assert a global extension of all the old auxiliary laws or a full two-sided coupling.
5. Use `blocks.build(Path("sparse"))` to get 34 exact conditional matrices for the position extension. To separate a failed direction, scale it to integers and call `blocks.cut(B, v)`. Shift returned local variable indices by the old column count. Check the actual sign in exact arithmetic. Every integer vector gives a valid row. The 344 exported positional sign tests cover finitely many directions only.

## Conventions and checks

- The orientation order is (e,c,a,b) in all square table calls. Label codes in the seven-class law are 0, +, −, 6, conjugate 6, 8, tail. In J, labels are 0, +, −, H. Histograms on the two sets of three exterior parallel links follow this four-class order. J variables are per ordered event. The orbit key is minimized over exchanging (e,g) with (c,h), swapping a,b and global conjugation including histograms. The mock reference uses 16,424 such J columns. Histograms use ('hist',0,eta) as a full four-opposite mass. Slot 7 in the zero-based count vector is a sole higher opposite.
- The bridge deliberately takes symbols and column indices as inputs. Its synthetic test uses independent uniform four-color labels. It checks all equations and sign cuts and rejects a corrupted mass. This test cannot verify the interface to an absent implementation. Compare the old keys, masses, orientation rules, orbit sizes, source order and callback before accepting a new certificate.
- Stored files use gzip-compressed JSON Lines. In compact.jsonl.gz and position.jsonl.gz each line is [representative, orbit size, list of projections]. Each projection is [family, key, numerator, denominator], multiplying the total orbit mass. The 4near and 4side entries have weight four per column. The extra 4side fields record the distinguished letter, exterior histogram, exterior vacancy pattern expressed as occupancy bits, and the bit for all six exterior legs vacant. They are available for a later two-sided coupling.
- The two signs files contain integer sparse cuts in local numbering. In leg_matrices.jsonl.gz each line is [ordered opposite labels, upper triangle], where each cell holds [i,j,[[column,numerator,denominator],...]]. The first arm is the least significant bit of i or j.
- The original proof used a different numerical optimization. Its saved dual cannot certify a stronger result simply by appending new columns. Recheck full weak duality with every equation, multiplier, sign and remaining coefficient. A feasible point in the enlarged finite model can obstruct this method without contradicting the physical inequality.

