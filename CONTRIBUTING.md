# Saving a reproducible checkpoint

When a new fit improves a public bound, keep its proof together with the result. Start a branch as soon as the exact replay passes. This makes the checkpoint recoverable even while the larger calculation continues.

1. Save the integer multipliers, all directions required to construct their rows, the coupling and a digest of the ordered matrix. Include a script that reproduces the row selection. Keep any earlier certificate needed for the reconstruction.
2. Replay from a clean checkout without local caches. Test an invalid vector. Include spectral or other side checks for each new coefficient and state which analytic steps remain assumptions.
3. Record the command, dependencies and conservative decimal in the reproduction guide and result table. Refresh the relevant SHA-256 manifests. Keep exploratory solver estimates separate from certified values.
4. Open a pull request with the exact before and after values. Confirm that the public replay jobs pass on the proposed commit and on main after merge. Use the merged commit link as the reference for the result.

For the regenerated calculation at six, the workflow checks the number printed by the verifier against the result table. To update its manifest from the repository root on Linux, run

~~~sh
find beta6 -type f ! -name SHA256SUMS ! -name '*.pyc' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > beta6/SHA256SUMS
sha256sum --quiet -c beta6/SHA256SUMS
~~~

Only tracked proof files should be in that directory. Keep trial fits elsewhere. The [reproduction guide](REPRODUCING.md) lists the tests by coupling.

For the calculation at 6.4, keep every released multiplier in the [checkpoint table](beta64/README.md) and the [integer replay](beta64/src/results33.py). A new program length needs its own [ordered matrix digest](beta64/src/bind33.py). The replay checks every archived dual and tests damaged inputs. Refresh both the 6.4 and shared geometry file hashes from the repository root with a clean source tree.

~~~sh
find beta64 certificates/conditional/prior/archive/adjacent/src -type f ! -name SHA256SUMS ! -name '*.pyc' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > beta64/SHA256SUMS
sha256sum --quiet -c beta6/SHA256SUMS beta64/SHA256SUMS
log=$(mktemp)
python3 -I -B beta64/run_checks.py > "$log"
python3 -I -B -S beta64/check_claim.py "$log"
~~~
