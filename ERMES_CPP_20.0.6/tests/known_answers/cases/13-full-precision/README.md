# 13-full-precision (the full-precision output change)

**Claim.** ERMES writes E in its GiD ASCII results with every digit of the double: on P1 h1, ERMES's E at the 4 printed
Gauss points matches an independent finite-element solver of the same discrete problem, stored in complex128 and run on
ERMES 20.0.6's constants, to 1e-11 (relative L2, volume-weighted).
**Judged.** As case 01a (errors against the exact plane wave on h1 and h2, p_min 1.5), with check B the pair against the
complex128 field, delta 1e-11. Reported: the significant digits of every real in h1's rE and iE blocks.
**Where it comes from.** Case 01a's inputs, copied unchanged; the complex128 field is that of case 01a's independent solver
(not included), run on ERMES 20.0.6's constants.
**Expected.** XFAIL on the 20.0.6 release (six digits: pair 5.5e-7, digits median 6); XPASS with the full-precision change
(17 digits: pair 9.8e-14 on a build with the change). When that change is merged, `expect`
becomes "pass". Until then XFAIL and XPASS both leave the suite's exit status at 0, so on a build with the
change read the verdict: **XFAIL there is a regression** (the build has lost full precision).
The case checks only the GiD ASCII results (rE, iE through gidpost); the `Integrals/`, `Fields/`, `Power_Balance` and
`Export_J_Sources` writers were checked once by separate runs when the change was made, not by the suite.
**Why 1e-11.** The floor expected from the two solves (estimated before the run) is 1e-13 to 1e-11; six digits allow about 7e-7.
**Does not test.** The other output streams (`Integrals/`, `Fields/`, `Power_Balance.dat`, `Export_J_Sources/`), the
`.post.msh` coordinates, a phase. Inputs: case 01a's, copied unchanged.
