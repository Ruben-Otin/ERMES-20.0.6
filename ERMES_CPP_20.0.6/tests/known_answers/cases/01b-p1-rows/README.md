# 01b-p1-rows (periodic-phase test P1, wave `z40`, Front-Back phase 231.4 deg)

**Claim.** The periodic rows carry the conjugate phase (the correction 20.0.6 made). EDG_1st, lambda/4 and lambda/8, 576 and 4608 tetrahedra, r = 2. p_min 0.5.
Pair on h1, against an independent finite-element solver written for these cases (on PyMFEM; not included): the closer of TH0 (rows conjugated, source without phase; what 20.0.6 solves) and TH (the complete tie: rows conjugated and the source phased), delta 1e-5; the closer's name is printed and stored (`pair_tie`).
**Where it comes from.** The periodic-phase test P1, as case 1a, with an oblique wave.
**Measured.** 20.0.6: e1 0.5170, e2 0.2450, p_obs 1.078, pair to TH0 7.5e-7 (to TH 0.257): PASS, 0.6 s, 0.06 GB. 20.0.5: e1 1.161, e2 1.191, p_obs -0.04, pair 1.30 to TH and 1.40 to TH0 (an earlier estimate of about 0.9 was the distance to TT0, the tie 20.0.5 solves; an earlier record also gives 1.3 to TH on this mesh): FAIL by both checks.
**Does not test.** Second-order elements (case 1c); the source's phase (the pair would also accept it, by TH).
