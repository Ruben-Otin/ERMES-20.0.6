# 01a-p1-zero (periodic-phase test P1, wave `normal`)

**Claim.** Periodic faces with phase 0 on both pairs carry a plane wave at the element's order (EDG_2nd, lambda/6 and lambda/12, 1944 and 15 552 tetrahedra, r = 2).
**Judged.** Relative L2 of E at the 4 printed Gauss points, volume-weighted, against the exact plane wave; p_min 1.5; pair to an independent finite-element solver written for these cases (on PyMFEM; not included) (tie TH; at phase 0 every tie is the same) on h1, delta 1e-5.
**Where it comes from.** The periodic-phase test P1 (a plane wave in a box with two pairs of periodic faces), N = 6 cells per wavelength on h1. The lambda/12 mesh was first run for this suite, on both executables.
**Measured (2026-12-11).** 20.0.6: e1 0.030597, e2 0.007625, p_obs 2.005, pair 5.5e-7, 25.7 s, 1.95 GB: PASS. 20.0.5: the same numbers (it passes on both, as designed).
**Does not test.** A phase; first-order elements; cyclic faces. Inputs are small (largest file 0.4 MB): no make_inputs.py.
