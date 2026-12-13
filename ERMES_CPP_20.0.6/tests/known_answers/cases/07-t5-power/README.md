# Case 07-t5-power: the Gaussian-beam source injects the beam's power

Written 2026-12-11.

**Claim.** In a vacuum box 6 lambda x 6 lambda x 3 lambda (30 GHz, box mesher, EDG_2nd), ERMES's Gaussian-beam Robin
source (w0 = 1.5 lambda, E0 = 1 V/m) injects the beam's power P = pi w0^2 E0^2 / (4 eta0) = 4.684257e-7 W. The judged
quantity is the relative error of P_in, the last row of `Integrals/Power_Balance.dat` (`ProblemType =
Calculate_Power_Balance;` after the solve), on lambda/2.5 (h1, 9450 tetrahedra) and lambda/3 (h2, 17 496; the record's
`h = 0.33 lambda`). `GB_port_match` is Standard (3), written explicitly (6th entry of `COMPLEX_NEUMANN_FLOW` in
`h?/T5-11.dat`), since the record was made with the 20.0.5 port. eps_ref = 1e-4 (the paraxial power is good to
about 1e-4), eps_floor 2e-6, check B a cap e2 <= 1.9e-3 (twice the record's e2 of 9e-4, plus eps_ref). The order is reported, not
judged (pre-asymptotic); `p_min` is set to -1e9 only so that the runner's check A cannot fail. `abs_s` (|s|, the beam
amplitude of the box field, and its volume-weighted version) is reported, not judged.

**Where it comes from.** The vacuum Gaussian-beam power test of an earlier study of ERMES, on a development build with the
power balance (meshes h = 0.4 and 0.33 lambda); the inputs were written by that study's script (not included).

**Measured, 2026-12-11.** ERMES 20.0.6 release: e1 3.070e-3, e2 9.183e-4, r =
1.228, p_obs 5.9 (reported), e2/cap 0.48: PASS; |s| = 1.0509, 1.0818. 24.7 s for both meshes, 1.53 GB. P_in, P_abs and |s|
equal a separate earlier run of the same meshes on 20.0.6 to every printed digit. ERMES 20.0.5: both meshes
solve (exit 0), no `Power_Balance.dat` is written and nothing is said: FAIL, as predicted (a new feature).

**Does not test.** The beam's amplitude: P_in agrees to 9e-4 while |E| is 8 % high at lambda/3 (from the earlier study);
the Gaussian-beam port under any `GB_port_match` but Standard; the power balance of lossy cases (case 9).
