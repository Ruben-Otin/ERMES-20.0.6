# Case 09-power-balance

**Claim.** P_in, P_out and P_abs of the power balance are the exact powers of the lossy WR-90 guide (sigma = 0.1 S/m, 0.5 W incident, 9 GHz).

**Where it comes from.** The lossy-guide power test of an earlier study of ERMES, on a development build with the power balance (lossy_wg_EDG_2nd, 4 and 2 mm). Exact: 1D TE10 solution, 0.4940830, 0.0592721, 0.4348109 W. Caps from that record. Needs ERMES 20.0.6's `Calculate_Power_Balance` (a new feature: 20.0.5 skips it, no Power_Balance.dat).

**What it does not test.** The residual P_in - P_out - P_abs is bookkeeping (zero by construction). Only the box mesher and vacuum-filled conductor; no beam, no plasma.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.
