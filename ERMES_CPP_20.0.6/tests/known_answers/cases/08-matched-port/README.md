# Case 08-matched-port: a TM beam at 20 degrees is absorbed by the matched beam port

Written 2026-12-11.

**Claim.** In a vacuum box (18 lambda x lambda/8 x 3 lambda, one cell across y, 30 GHz, w0 = 2.5 lambda), the Gaussian-beam port
with `GB_port_match` = Matched (4; written explicitly, material 9 of `h?/*/S-11.dat`) absorbs a TM beam meeting it at 20
degrees: |r(0)| -> 0 (exact value 0: the matched port is built to absorb this beam; its derivation is not included). EDG_1st; h1 = lambda/16 (82 944
tetrahedra), h2 = lambda/24 (186 624), D = 2, r = 1.5. Each mesh has a run A (PEC top) and a run B (a zero-amplitude flag-4
face on top, which absorbs the returning beam); |r(0)| = |(U_A - U_B)/(D_A - D_B)| at delta = 0 comes from the nodal E_x on
the node plane nearest mid-box in y, 81 angles, as `extract_r0.py` does. Floor 1e-4 (absolute), p_min 1.5, cap
e2 <= 2.1e-3.

**Where it comes from.** The record of the matched port on a development build before 20.0.6 (2026-11-29); the inputs were
written by that study's script (not included): TM beam, 20 degrees, tensor port, top PEC or flag 4, EDG_1st.

**extract_r0.py check.** The 2026-11-29 runs kept only their `.info` files (no fields), so the check was made against a later
run of the same inputs on 20.0.6 with stored fields: `extract_r0.r0` gives the `r_at_delta0` of the original analysis for the
lambda/16 and lambda/24 cases **bit for bit** (relative difference 0.0). Against the 2026-11-29 values (a different
executable) it differs by 6.6e-7 and 2.4e-7 relative to r(0).

**Generated input.** `h2/{A,B}/S-4.dat` (5.66 MB, over the 5 MB rule) is unpacked by `make_inputs.py` from `h2/S-4.dat.gz` (a plain
gzip, Python standard library; the unpacked sha256 is in case.json, equal to that of the file the original script wrote). All else is frozen.

**Measured, 2026-12-11.** ERMES 20.0.6: e1 2.419e-3, e2 1.044e-3, p_obs 2.07,
e2/cap 0.50: PASS. 78 s for four runs (70 to 93 s over several runs of the same inputs, with other jobs on the machine): **over the 60 s budget**; the cap
belongs to the record's meshes, so the case is kept (a capped case is not coarsened). 1.97 GB. r(0) equals that of the earlier 20.0.6 run to every digit. ERMES 20.0.5: the
runs finish but flag 4 injects nothing: the field is exactly zero in both runs, r = 0/0 = NaN: FAIL, as predicted.

**Does not test.** TE (one cell across y does not converge for TE); other angles; the bare (flag 3) port; the zero-amplitude
top's own behaviour beyond what the extraction cancels.
