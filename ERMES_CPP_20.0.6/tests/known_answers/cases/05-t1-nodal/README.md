# Case 05-t1-nodal

**Claim.** The empty WR-90 guide on the box mesher with nodal RME_2nd elements gives arg S21 = -1.1150569 rad.

**Where it comes from.** Guide T1 of an earlier study of ERMES, 4 and 2 mm. Check B is the cap 5.2e-4 rad (twice the error recorded in that study on 20.0.5, 2.6e-4).

**What it does not test.** The cap rests on that earlier record of ERMES's own error, not on an independent solver. Box mesher: equal port triangles, so the area weighting moves nothing.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.
