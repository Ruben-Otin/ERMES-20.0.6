# Case 11-wedge-vacuum: one toroidal mode through imported element matrices

Written 2026-12-11.

**Claim.** ERMES solves one toroidal mode n = 65 of a 2.5D vacuum field on a wedge one cell thick (R0 = 20 lambda, 2 lambda x 1.5 lambda
section, 30 GHz, EDG_2nd, cyclic faces at phase 0, `Import_VEM_On`, `Full_matrix`): the n terms enter as one imported
60 x 60 complex matrix per tetrahedron. Judged: relative L2 error of Et at the 4 printed Gauss points, volume-weighted, against
the exact outgoing wave (`reference/exact_h?.npz`, complex64, with the volumes), on h1 = 8 and h2 = 16
cells per wavelength (1152 and 4608 tetrahedra, 7578 and 29 746 unknowns). Check B: the difference from an independent
wedge solver written for these cases (not included) on h1 (`reference/pair_h1.npz`) <= 1e-5.

**Mesh ratio.** r is computed from the tetrahedra: 1152 and 4608, r = (4608/1152)^(1/2) = 2.0 exactly, D = 2. case.json and
the runner use the tetrahedra. The order is then 1.99 (1.98 if r were computed from the unknowns, 7578 and 29 746); nothing
is judged differently.

**Where it comes from.** An earlier study of the wedge with imported matrices (case `n`, order 2); inputs, exact and pair
references were written by its scripts, unchanged (not included).

**Generated inputs.** The imported matrices (66.4 MB and 265.4 MB) are written by `make_inputs.py` (numpy only; it makes the mesh
again from N and checks the frozen `W-1.dat`/`W-4.dat` against it). **Acceptance check, in the environment where the references
were made (numpy 2.5.5): its files equal byte for byte those the original script writes, both meshes**, and their sha256 prefixes
equal the matrix hashes recorded with the original runs of 2026-12-04 and 2026-12-11 (`c8a64516c7f1f1d6`, `5da87182d5c69a7d`).
case.json stores per file length (complex entries), Frobenius norm, plain sum and sha256. `Vector_R_IVEM.bin` (the Robin faces,
1.1 and 4.4 MB; needs Hankel functions) is frozen in `h?/`. `make_inputs.py` takes about 2 s for both.

**Measured, 2026-12-11.** ERMES 20.0.6: e1 2.107e-2, e2 5.290e-3, p_obs 1.99, pair
6.14e-7: PASS. 2.2 s for both, 0.25 GB. `W.post.res` and `Vector_Xo.bin` are **byte-identical** to a separate earlier run on the
same executable. ERMES 20.0.5: identical numbers, PASS, not CHANGED.

**Does not test.** Plasma (case 12); Herm-Symm storage with imported matrices (the case uses `Full_matrix`; see "What the suite
does not cover" in the top README); an unstructured mesh; first order.
