# Known-answer tests for ERMES

Written 2026-12.

This folder holds fifteen ERMES cases whose answers are known without ERMES. Each case is checked against an exact
solution, or against a finite-element solver written separately from ERMES for these cases. The suite needs no GiD and
no Gmsh: the ERMES input files are frozen in each case's folder. It needs only Python 3 and numpy (run with Python 3.12 and numpy 2.5). The
Windows executable of the release is in this repository, `ERMES_20.0.6/ERMES.gid/execs/win/ERMES_20.0.6.exe`. The
independent solver, and the scripts that made the stored references, are not included: only their outputs are.

The folder holds:
- `run_suite.py`, the runner;
- `ermes_read.py`, a small reader of ERMES's output files (the `.info` file, the GiD ASCII results,
  `Integrals/Power_Balance.dat`);
- `extract_r0.py`, the reflection coefficient of case 8;
- `cases/<NN-name>/`, one folder per case: `case.json`, `quantities.py`, the frozen inputs (`h1/`, `h2/`), the
  reference files (`reference/`) and a `README.md` with the case's claim, where it comes from and what it does not test.

## Running it

    python run_suite.py --ermes <ERMES executable> [--only 04,06] [--out <folder>] [--keep]

- `--only` takes case names, or the start of them, separated by commas (`04` or `04-b1`).
- Each case runs in a fresh temporary folder, deleted afterwards. `--keep` keeps it. `--out <folder>` runs each case in
  `<folder>/<case>` instead, and keeps it.
- `--cases <dir>` points at another folder of cases (by default `cases/` beside the runner).

Each ERMES process runs on one thread (`OMP_NUM_THREADS=1`) and is stopped after 120 s. The runner clears
`ERMES_SOLVER`, `ERMES_BLAS` and `ERMES_ORDERING`, so a value set in the shell does not change the solver under test. Cases 8, 11 and 12 first write
their large inputs (over 5 MB) with their own `make_inputs.py`; the runner calls it and checks what it wrote.

The runner prints one line per judged quantity and one line per case: the verdict (PASS, FAIL, XFAIL or XPASS),
"CHANGED" or "not changed" against the stored outputs of the 20.0.6 release, the time and the peak memory. It also
prints the executable's sha256 beside the release's. It writes `results.json` (in `--out`, else the current folder)
and exits with status 1 if any case FAILs, 2 if `--only` or `--out` is refused, else 0.

`--store-release` rewrites each case's stored release outputs: `reference/release/`, `reference/release_values.json`,
`reference/release_fields.npz`, and the keys `measured`, `release_outputs_sha256` and `mesh` of `case.json`. It runs
only with the release executable (sha256 prefix 8e082d9f), and stores a case only when its verdict is the expected one
(PASS, or XFAIL for a case expected to fail). For any other executable, or verdict, it needs `--override-reason "..."`,
and the reason is written into `case.json` as `release_rewrite_reason`. A change that alters every printed digit on
purpose, such as writing results at full precision, is the time to use it.

## What a PASS claims

Each judged quantity is computed on two meshes, a coarse one h1 and a fine one h2. Let e1 and e2 be its errors
against the reference, in the quantity's norm. A quantity passes when both of these checks hold.

**Check A: the order.** p_obs = ln(e1/e2) / ln r must be at least p_min. The mesh ratio r = (N2/N1)^(1/D) is computed
from the numbers of tetrahedra N1 and N2 in the two input files; D is 2 for meshes one cell thick (cases 8, 11 and 12)
and 3 otherwise. The order is judged only where e2 ≥ 10 (eps_floor + eps_ref). Below that the runner prints "at the
floor", and check A counts as passed.

**Check B: a paired difference, or a cap.**
- *Pair* (cases 1a to 4, 11, 12 and 13): on the same mesh, ERMES's output must differ from the independent solver's
  output by at most delta = 1e-5 (1e-11 for case 13). For fields, this is the relative L2 difference over all printed
  points of h1, weighted as the error. For S-parameters, it is the largest |S_ERMES - S_ref| over the complex S11 and S21
  of every run of the case, on both meshes. The independent solver's outputs are stored files, never ERMES output.
- *Cap* (cases 5 to 9, which have no independent solver): e2 must be at most e_cap. The cap is
  max(2 e2_rec, 10 eps_floor) + eps_ref, where e2_rec is the error of an earlier, checked run of ERMES on the fine mesh.

**A case passes** when every judged quantity passes both checks, every run ends with the expected exit status, every
output file is present and read, no value is NaN, and no run takes over 120 s. Anything else fails it. A check that
cannot be evaluated (no result, or e1, e2, r or the pair missing or NaN, r ≤ 1, or an order undefined above the floor)
is printed INVALID and fails the quantity.

Two meshes show an error ratio consistent with an order; they do not show convergence. A PASS does not claim that the
meshes are fine enough for a physics study. ERMES's own earlier output is never the reference.

**Floors.** eps_floor is set by the digits ERMES prints:

| Quantity | Norm | eps_floor |
|---|---|---|
| field at the printed points | relative L2 | 2e-6 (six significant digits are printed) |
| arg S | absolute | 2e-6 rad (the phase is printed to 1e-6 rad) |
| attenuation alpha | relative | 1.2e-4 (two \|S21\| at 2e-6 each, over alpha L = 0.034) |
| P_in, P_out, P_abs | relative | 2e-6 (seven digits printed) |
| \|r(0)\|, whose reference is 0 | absolute | 1e-4 |

eps_ref is 0 except in case 7 (1e-4: the paraxial beam power is good to about 1e-4).

**p_min** is k - 0.5 for fields and S-parameters, where k is the element order (1 for EDG_1st, 2 for EDG_2nd and
RME_2nd). Second-order elements converge at 1.99 to 2.00 on the field cases that pass, and first-order ones at 1.08 (case 1b).
S-parameters and powers converge faster than fields, so for them p_min is a floor, not a prediction. Case 8 uses
p_min = 1.5 with first-order elements, because |r(0)| converges at order 2.0 to 2.1. Case 7's order is reported and not
judged (its two meshes are not yet in the asymptotic range), so it rests on its cap.

**What each check catches.** The order check cannot see a change that keeps the order but multiplies the error, or an
offset well below e2. The pair check sees those: on 20.0.6, ERMES and the independent solver
agree to the printed digits (3e-8 to 1.3e-6 over the paired quantities), and each issue found so far moved them apart by
more: 1.3 in case 1b and 1.2e-3 in case 2 on 20.0.5, and 0.052 in case 1c on 20.0.6. In case 4 on 20.0.5 the margin is
smaller (3.6e-5 against delta 1e-5). The
pair check cannot see an error the two solvers share (the mesh, the weak form, the quadrature, the imported matrices).
Such an error that falls at order p_min or faster passes the paired cases at any size. The cap is weaker: it lets the
error double before it fails, and an error on the coarse mesh alone raises the order and passes check A.

**Expected failures.** A case may carry `"expect": {"fail": "<reason>", "by": "B"}`. It is **XFAIL** when every run
ends with status 0, every output is present and read, and the named check fails. A crash, a missing file, a parse error
or a time-out is FAIL, as for any case. An XFAIL does not bound the failure: while a
case is expected to fail, only CHANGED shows it getting worse. It is **XPASS** when it passes. Neither XFAIL nor XPASS fails the suite; XPASS
is printed at the end, since it means the expected failure has gone. `"expect": "fail"` is accepted too, and then any
check may fail the case.

**The regression layer: CHANGED.** Each case stores the outputs of the ERMES 20.0.6 release (commit e4655cd2,
`ERMES_20.0.6.exe`, sha256 prefix 8e082d9f). A run whose outputs differ from them is reported CHANGED beside its
verdict. CHANGED reports; it never decides a verdict. It has two parts:
- every number a case returns among its `values` is compared with `reference/release_values.json`, with one tolerance,
  2e-6 x max(1, |stored|). This may report a change below a quantity's floor;
- the field cases (1a to 1c, 11 and 12) also return ERMES's E on each mesh. Each field is compared with
  `reference/release_fields.npz` by relative L2 over all its values, and flagged above the quantity's eps_floor (2e-6).
  A stored field that the case no longer returns is flagged too.

When the outputs could not be read, the line says "not compared". Whoever reads CHANGED decides whether the change was
intended.

**The generated-input check.** Before a case with a `make_inputs.py` runs, each file it wrote is checked against
`generated_inputs` in `case.json`. The length must be equal, and the Frobenius norm must agree to 1e-10 relative. The
plain sum of the file's complex entries, and the weighted sum sum_k w_k z_k with w_k = (k + 1/2)/n, must each agree to
max(1e-10 |stored sum|, 100 eps sqrt(length) x norm). The weighted sum is there because the wedges' imaginary parts
nearly cancel in the plain sum. A file that differs fails the case with "generated input differs". The check is a
tolerance, not a hash, because BLAS may change the last digits on another machine. A `make_inputs.py` that fails also
fails its case.

## The cases

| # | Case | What it claims | Reference | Check B | On 20.0.5 |
|---|---|---|---|---|---|
| 1a | `01a-p1-zero` | Periodic faces with phase 0 carry a plane wave at the element's order (EDG_2nd) | the exact plane wave | pair | passes |
| 1b | `01b-p1-rows` | The periodic rows carry the conjugate phase (EDG_1st) | the exact plane wave | pair | FAIL by both checks (pair 1.3 to 1.4): the rows carry no phase |
| 1c | `01c-p1-phased` | Phased periodic faces give the complete tie (EDG_2nd) | the exact plane wave | pair | XFAIL too, for a larger failure (pair 1.22: the rows carry no phase) |
| 2 | `02-te10-port-area` | A port with unequal triangles weights each by its area | alpha of the guide with its ends, 0.3413320 Np/m | pair | FAIL by B (pair 1.16e-3) and A (p_obs 1.40): the port ignores the triangle area |
| 3 | `03-stage1` | Wall loss (B2) and a dielectric slab (B3) give the exact S-parameters | alpha with the ends; the exact slab formula | pair | FAIL by B (B2 lossy on both meshes; B2 lossless and B3 at 4 mm): the same |
| 4 | `04-b1` | An empty WR-90 guide gives arg S21 = -1.1150569 rad | the exact TE10 solution | pair | FAIL by B at 4 mm (3.6e-5): the same |
| 5 | `05-t1-nodal` | The same guide with nodal RME_2nd elements on the box mesher | the exact TE10 solution | cap 5.2e-4 rad | passes |
| 6 | `06-t2-short` | A guide shorted at the far end gives arg S11 = +0.9114789 rad | the exact TE10 solution | cap 2.5e-4 rad | passes |
| 7 | `07-t5-power` | The Gaussian-beam source injects the beam's power | pi w0^2 E0^2/(4 eta0) | cap 1.9e-3 | FAIL: no `Power_Balance.dat` (a new feature) |
| 8 | `08-matched-port` | The matched beam port absorbs a TM beam at 20 degrees: \|r(0)\| -> 0 | 0 | cap 2.1e-3 | FAIL: no matched port, the field is zero (a new feature) |
| 9 | `09-power-balance` | P_in, P_out and P_abs of a lossy guide are the exact powers | the exact 1D TE10 solution | caps 2.0e-5, 8.4e-5, 2.4e-5 | FAIL: no `Power_Balance.dat` (a new feature) |
| 10 | `10-exit-status` | Each failure ends with the documented exit status (seven runs) | the documented status | none | FAIL: noconv, lu-retry, plasma-empty and plasma-missing return 0 |
| 11 | `11-wedge-vacuum` | One toroidal mode of a 2.5D vacuum field, through imported element matrices | the exact wave, stored | pair | passes |
| 12 | `12-wedge-plasma` | The same in a magnetised cold plasma (sub-cases cyl, cut, rz) | the exact field, stored | pair | passes |
| 13 | `13-full-precision` | ERMES writes E with every digit of the double | the exact plane wave; pair against a complex128 field, delta 1e-11 | pair | XFAIL, as on 20.0.6 |

Case 1b tests the correction 20.0.6 made to the periodic rows. Its pair accepts the tie that 20.0.6 solves (rows
conjugated, source without phase) and also the complete tie, so it keeps passing once the source gets its phase too.
Case 1c accepts only the complete tie. It is expected to fail until the source on elements touching the periodic faces
carries its phase; on a build with that change it passes (order 2.00, pair 6.7e-7). Case 13 is expected to fail on the 20.0.6 release, which prints six significant digits (pair
5.5e-7), and to pass once results are written at full precision (pair 9.8e-14 on a build with that change). On such a
build, an XFAIL of case 13 means full precision has been lost.

## Expected results

- **ERMES 20.0.6 release:** 13 PASS and 2 XFAIL (cases 1c and 13); exit status 0.
- **ERMES 20.0.5:** cases 1b, 2, 3, 4 and 10 fail by the issues that 20.0.6 corrected: the periodic rows' phase, the
  port's triangle areas, and the exit status on failure. Cases 7, 8 and 9 fail because their feature is new in 20.0.6.
  Cases 1c and 13 are XFAIL on both versions (case 13: pair 5.5e-7, as on 20.0.6). Cases 1a, 5, 6, 11 and 12 pass on
  both. In all: 5 PASS, 8 FAIL, 2 XFAIL; exit status 1.

**Time.** The whole suite takes 4 to 6 minutes on one thread (240 to 335 s over three runs on one desktop). Each ERMES process may take at most 120 s. The aim
was 60 s per case, both meshes together. Case 8 takes 70 to 93 s, over that aim; it is kept because its cap belongs to
its meshes, and it is well under the 120 s limit. The largest peak memory of one ERMES process is about 2 GB (cases 1a,
8 and 13). Off Windows, the peak printed is the largest of any process so far, not the case's own.

**Size.** The folder is about 80 MB, mostly the frozen inputs of cases 8 and 12. The largest generated inputs (the
wedges' imported matrices, about 66 and 265 MB a mesh) are written at run time and deleted with the work folder.

## Writing a case

A case is a folder `cases/<NN-name>/`. Its `case.json` gives:

```json
{
 "name": "04-b1", "claim": "one sentence",
 "runs": [{"id": "h1", "dir": "h1", "problem": "WG", "mesh": "h1", "expect_status": 0},
          {"id": "h2", "dir": "h2", "problem": "WG", "mesh": "h2", "expect_status": 0}],
 "mesh": {"N1": 0, "N2": 0, "D": 3, "r": 0.0, "tets": {"h1": 0, "h2": 0}},
 "quantities": [{"name": "argS21", "judged": true, "norm": "abs", "unit": "rad", "reference": -1.1150569,
                 "eps_floor": 2e-6, "eps_ref": 0, "p_min": 1.5,
                 "check_b": {"kind": "pair", "delta": 1e-5}},
                {"name": "absS11", "judged": false}],
 "expect": "pass",
 "generated_inputs": {"h1/x.dat": {"length": 0, "fro": 0.0, "sum": [0.0, 0.0], "wsum": [0.0, 0.0], "sha256": "..."}}
}
```

- `check_b` is `{"kind": "pair", "delta": 1e-5}` or `{"kind": "cap", "e_cap": 5.2e-4}`.
- `expect` is `"pass"`, `"fail"`, or `{"fail": "<reason>", "by": "B"}` (`"by"` may be `"A"`, `"B"` or null).
- `mesh.tets` holds the number of tetrahedra of each mesh; the runner checks the inputs against it. A quantity on
  geometries other than h1 and h2 names its pair of meshes under `"meshes"` (case 3).
- `measured`, `release_outputs_sha256` and `mesh` are written by `--store-release`.

Its `quantities.py` defines one function, which the runner calls once the runs have finished:

```python
def quantities(case_dir, run_dirs, read):
    """case_dir: the case folder (for reference/); run_dirs: {run id: folder of the finished run};
    read: the ermes_read module.
    Returns {quantity name: {"e1": float, "e2": float,     # errors on h1 and h2, in the quantity's norm
                             "pair": float or None,        # |ERMES - independent solver| for pair cases, else None
                             "values": {...},              # the raw outputs, for CHANGED
                             "fields": {label: array}}}    # optional: fields for the field-level CHANGED
    A reported (not judged) quantity returns {"values": {...}} only. An optional "note" string is printed."""
```

The runner does the rest from `case.json`: r, p_obs, the floor, checks A and B, exit statuses, time-outs, NaN, the
verdict, CHANGED, the printed lines and `results.json`. A case with an input over 5 MB writes it with
`python make_inputs.py <workdir>`, numpy only, at the paths named in `generated_inputs`.

## What the suite does not cover

- **The cold-plasma tensor printout:** too large (79 872 tetrahedra, 4.75 GB, 1016 s).
- **The Microwave_Filter example:** first order in the edge size, a reference good to 3e-3 rad only, and a phase
  scatter of 0.005 rad between meshes of one size.
- **The reflection formula of the bare Gaussian-beam port:** 12 to 36 s a run and 28 runs. Case 8 keeps the matched
  port.
- **The TE matched port:** one cell across y does not converge for TE, and four cells take 110 to 187 s.
- **The damped plasma slab:** no exact reference.
- **Nodal elements other than RME_2nd, A-V potentials and contact elements:** no checked case yet.
- **Out-of-memory runs and runs on several threads:** an address-space limit has no portable form, and the exit status
  with several threads varied between runs.
- **Herm-Symm storage with imported element matrices.** With Herm-Symm, the terms of an imported element matrix in any
  material other than vacuum are lost without a message (the field error was 2.0 against 0.021 with `Full_matrix`).
  20.0.6 handles this input as 20.0.5 did. Whether it is an issue or a restriction to document is for the ERMES authors
  to say; the wedge cases use `Full_matrix`.

The caps of cases 5 to 9 rest on an earlier record of ERMES's own error, not on an independent solver, so a change that
less than doubles their error passes. Case 10 tests behaviour only, on one mesh.
