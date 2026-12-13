# Case 02-te10-port-area

**Claim.** S-parameters of a port with unequal triangles are right: each triangle is weighted by its area. B2G is the guide B2 (100 mm, 10 GHz, narrow walls sigma = 5.8e3 S/m) on a mesh whose edge falls from h to h/2 at the narrow walls, so the port triangles differ in area. alpha = -ln(|S21| lossy / |S21| lossless)/L against 0.3413320 Np/m (the guide with its ends).

**Where it comes from.** The study of the port's area weighting that led to the change in 20.0.6 (B2G, 4 and 3 mm). Check B: the port of an independent finite-element solver written for these cases (on PyMFEM; not included), with each triangle weighted by its area, 4 runs.

**What it does not test.** Order: at 4 and 3 mm alpha is within 10 (eps_floor) of the reference on 20.0.6, so check A is at the floor and the case rests on check B. Not the port's coupling to other modes, nor lossless-only guides.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.
