# Case 10-exit-status

**Claim.** Each failure ends with the documented exit status. Seven runs on T1: ok-direct (0), noconv (QMR, max_it = 1: 2), lu-retry (tolerance 1e-20: 2), bad-parse (1), missing-file (1), plasma-empty (1), plasma-missing (1).

**Where it comes from.** Exit-status tests made on a development build with the exit-status change that 20.0.6 took up. On 20.0.6 all seven return the expected status, so no run had to be replaced (the suite's rule: a run meant to return 2 that does not is replaced by max_it = 1 with BiCG, then tolerance 1e-30 with QMR).

**What it does not test.** No memory-limit runs (Windows has no address-space limit), no multithreaded runs. The `.info` message is reported, not judged.

The rule (the top README.md), the references and the caps are in `case.json`; they are not to be changed after seeing a run. Release outputs of ERMES 20.0.6 (the regression layer) are in `reference/release/` and `reference/release_values.json`.

**Regression only.** The expected result of ok-direct is "0, outputs equal to the stored ones": the runner reports the equality
of the outputs only as CHANGED, which never decides. The pass rule of this case is the seven exit statuses.
