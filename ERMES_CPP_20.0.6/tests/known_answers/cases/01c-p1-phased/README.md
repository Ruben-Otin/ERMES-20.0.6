# 01c-p1-phased (periodic-phase test P1, wave `z40`, Front-Back phase 231.4 deg)

**Claim.** Phased periodic faces give the complete tie, at second order. `expect`: fail, by check B (the source on elements touching the periodic faces carries no phase).

**Where it comes from.** The periodic-phase test P1, as case 1b, with second-order elements. Pair on h1 against an independent finite-element solver written for these cases (on PyMFEM; not included), tie TH only.

**Coarsened by the suite's budget rule** (a paired case over 60 s is made one step coarser on both meshes, and kept only if a third, finer mesh, run once, gives an order within 0.3 of the pair's). The first choice of lambda/6 and lambda/12 (1944 and 15 552 tetrahedra) took 64.0 s on 20.0.6 (limit 60 s; the factorisation has twice the operations of case 1a's on the same mesh). Made one step coarser on both meshes: **N = 5 and 10 cells per wavelength, 1200 and 9000 tetrahedra, r = 1.957** (within 0.1 of 2). The pair file was remade with the same independent solver, unchanged (z40, N5, p2, TH).
Third mesh, run once and not shipped: N = 11 (12 342 tetrahedra) gives e3 = 0.02417; the order from h2 to it is 1.106 against the pair's 1.336, a difference of 0.23 (limit 0.3): the case stays.
The original pair gave e1 0.0524, e2 0.0220, p_obs 1.25, pair to TH 0.0428, 64.0 s, 2.72 GB (outputs not shipped).

**Measured on the shipped pair.** 20.0.6: e1 0.0666, e2 0.02715, p_obs 1.336 (below p_min 1.5, so check A also fails), pair to TH 0.0522, 17.8 s, 1.36 GB: XFAIL. 20.0.5: e1 1.214, e2 1.241, pair 1.22, 11.9 s: XFAIL (fails on both versions).

**Does not test.** First-order elements (case 1b). On a build whose source carries the phase it passes (XPASS: p_obs 2.00, pair 6.7e-7).
