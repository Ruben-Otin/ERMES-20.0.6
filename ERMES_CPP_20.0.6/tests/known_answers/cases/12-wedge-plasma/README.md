# Case 12-wedge-plasma: the wedge in a magnetised cold plasma

Written 2026-12-11.

**Claim.** The wedge of case 11, now with a nodal electron density and a magnetic field (Cold_plasma, `Full_matrix`, the
same imported matrices), three sub-cases: `cyl` (density 0.1 + 0.2 (1 - s)^2 of the cut-off density, constant along Z; the exact
field solves four ODEs in R), `cut` (0.1 + 0.6 (1 - s)^2, one mode evanescent near the inner face), `rz` (varies along R and Z;
the exact field is the vacuum wave made a solution by a volume source). The exact fields were checked against their equations
to residuals of 1e-12 when the references were made (the script is not included). Each of the three is judged as
case 11: error against the exact Et at the printed points on h1, h2, and the pair difference on h1 against an independent
wedge solver written for these cases (not included) (<= 1e-5). Runs `h1_cyl` ... `h2_rz`, folders `h?/<case>/`.

**Where it comes from.** An earlier study of the wedge in plasma (variant `n`, order 2); exact fields and pair fields were
written by its scripts, unchanged (not included). The plasma reference uses CODATA 2018 constants, 20.0.6 uses 2022: at most
1.4e-8 relative, far below the pair delta.

**Expected `.info` warning.** ERMES prints "cold plasma species are not quasi-neutral": expected, since the case has
electrons only (the original study tested no ions). It is not an error.

**Generated inputs.** The matrix does not depend on the plasma, so the three sub-cases of a mesh share one file; `make_inputs.py`
(numpy only) writes it once per mesh and hard-links it into the other two folders (copies where linking fails). Acceptance:
**byte for byte equal, in the environment where the references were made, to the six files the original script writes** (and
to the vacuum case's). The six per-sub-case `Vector_R_IVEM.bin` (Robin data with the plasma's exact field and, for rz, the source; 1.1 and 4.4 MB) and the
nodal `ne_nodes.dat`, `Be_nodes.dat` are frozen. Running all of `make_inputs.py` takes about 5 s and 1 GB of disk; delete it after the run.

**Measured, 2026-12-11.** ERMES 20.0.6: cyl e1 1.481e-2, e2 3.715e-3, p_obs 2.00,
pair 1.26e-6; cut 7.408e-3, 1.868e-3, 1.99, 8.15e-7; rz 2.113e-2, 5.320e-3, 1.99, 6.16e-7: PASS. 6.2 s for the six runs, 0.26 GB.
Fields and solution vectors byte-identical to a separate earlier run on the same executable. ERMES 20.0.5: same numbers,
PASS, not CHANGED. N1, N2, r: as the note in case 11's README (tetrahedra, 1152 and 4608, r = 2.0).

**Does not test.** Collisions, ions, a beam source, Herm-Symm storage, unstructured meshes, first order.
