# Case 03-stage1

**Claim.** Wall loss (B2) and a dielectric slab (B3) give the exact S-parameters: relative error of alpha for B2 (100 mm, 10 GHz, with its ends), error of arg S21 for B3 (eps_r = 2.2 slab, 9 GHz).

**Where it comes from.** Earlier comparisons of ERMES with an independent finite-element solver written for these cases (on PyMFEM; not included) (Gmsh meshes B2 and B3 at 4 and 2 mm; that solver's port results, with each triangle weighted by its area, are the pair files). r is per quantity (B2: 1.78, B3: 1.61).

**What it does not test.** Not the |S11| (reported only); not meshes finer than 2 mm; the exact B2 alpha includes the ends (ends.json), not the infinite guide's 0.3413238.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.

**Note.** On 20.0.6 alpha of B2 is at the floor on both meshes (e2 4.9e-5 against 1.2e-3), so its check A
is vacuous there, as for case 2; the case rests on check B for B2's alpha. The mesh ratio r is per
quantity, so `mesh.N1` and `N2` in case.json are 0; the runner checks each mesh's tetrahedra against `mesh.tets`.
