# Delaunay–Fortune Evidence Report

## 1. Differential Fuzzing Campaign

- Seed: `20270808`
- Compared runs (`Status::Ok`): `5000000`
- Overflows (counted separately): `0`
- Mismatches: `0`

| Generator | Config |
|---|---|
| uniform | n in [5, 25], U(-1000, 1000) |
| clustered | n in [8, 28], 4 centers at (+-500, +-500), N(0, 2) |
| grid_snapped | n in [5, 25], integer grid [-8, 8]^2 |
| cocircular_perturbed | n in [5, 20], r=10, jitter U(-1e-9, 1e-9) |
| collinear_perturbed | n in [5, 20], y=0.5x, jitter U(-1e-9, 1e-9) |

## 2. Degeneracy Survival Matrix

| Category | Passed | Note |
|---|---|---|
| square_grid | PASS | dual == oracle, dups=0 |
| hex_grid | PASS | dual == oracle, dups=0 |
| single_cocircular_ring | PASS | dual == oracle, dups=0 |
| concentric_cocircular_rings | PASS | dual == oracle, dups=0 |
| collinear_run | PASS | dual == oracle, dups=0 |
| all_collinear | PASS | AllCollinear matched |
| exact_duplicates | PASS | dual == oracle, dups=3 |
| near_duplicates | PASS | dual == oracle, dups=0 |
| two_topmost_y_ties | PASS | dual == oracle, dups=0 |
| three_topmost_y_ties | PASS | dual == oracle, dups=0 |

## 3. Performance & Peak RSS Scaling

| Algo | Dist | n | median (s) | p05 (s) | p95 (s) | peak RSS (bytes) |
|---|---|---:|---:|---:|---:|---:|
| fortune | uniform | 10 | 0.000141 | 0.000125 | 0.000196 | 1818624 |
| oracle | uniform | 10 | 0.000008 | 0.000006 | 0.000043 | 1687552 |
| fortune | uniform | 100 | 0.002857 | 0.002755 | 0.002892 | 2244608 |
| oracle | uniform | 100 | 0.000211 | 0.000200 | 0.000291 | 2146304 |
| fortune | uniform | 1000 | 0.029427 | 0.029129 | 0.029661 | 4341760 |
| oracle | uniform | 1000 | 0.009733 | 0.009687 | 0.009902 | 3260416 |
| fortune | uniform | 10000 | 0.274467 | 0.271615 | 0.275834 | 24182784 |
| oracle | uniform | 10000 | 0.793208 | 0.793067 | 0.793864 | 8896512 |
| fortune | clustered | 10 | 0.000226 | 0.000200 | 0.000286 | 1818624 |
| oracle | clustered | 10 | 0.000008 | 0.000007 | 0.000042 | 1671168 |
| fortune | clustered | 100 | 0.002592 | 0.002568 | 0.002777 | 2244608 |
| oracle | clustered | 100 | 0.000227 | 0.000223 | 0.000324 | 2146304 |
| fortune | clustered | 1000 | 0.032425 | 0.031932 | 0.032544 | 4341760 |
| oracle | clustered | 1000 | 0.010005 | 0.009924 | 0.010063 | 3260416 |
| fortune | clustered | 10000 | 0.275655 | 0.267466 | 0.321991 | 24150016 |
| oracle | clustered | 10000 | 0.794593 | 0.793208 | 0.795447 | 8896512 |

### Log-Log OLS Growth Fit (`n >= 1000`)

| Algo | Dist | Slope | CV (`t/(n log2 n)`) | Verdict |
|---|---|---:|---:|---|
| fortune | uniform | 0.969745 | 0.176796 | consistent |
| fortune | clustered | 0.929486 | 0.221301 | consistent |
| oracle | uniform | 1.911133 | 0.718791 | inconclusive |
| oracle | clustered | 1.899939 | 0.712504 | consistent |

## 4. Robust vs Fast-Only Demonstration

- Input size: `6`
- `fast_wrong`: `true`
- `robust_ok`: `true`
- Note: fast-only diverged from robust oracle (cancellation)

## 5. Practice Caveat

Although Fortune's sweepline achieves asymptotic `O(n log n)` worst-case complexity, randomized incremental / Bowyer–Watson implementations often outperform it in wall-clock practice due to lower constant factors and simpler cache behavior.
