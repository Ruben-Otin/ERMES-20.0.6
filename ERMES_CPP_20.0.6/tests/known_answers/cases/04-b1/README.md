# Case 04-b1

**Claim.** TE10 ports and an empty WR-90 guide (L = 40 mm, 9 GHz, Gmsh mesh) give arg S21 = -1.1150569 rad.

**Where it comes from.** The same comparisons as case 3 (B1 at 4 and 2 mm). Check B: the port of an independent finite-element solver written for these cases (on PyMFEM; not included), with each triangle weighted by its area.

**What it does not test.** A guide with no reflection: |S11| is reported, not judged. The port-sum difference (with minus without areas) is 3.6e-5 at 4 mm and 2.5e-6 at 2 mm, so only the 4 mm mesh can show the effect of the area weighting.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.
