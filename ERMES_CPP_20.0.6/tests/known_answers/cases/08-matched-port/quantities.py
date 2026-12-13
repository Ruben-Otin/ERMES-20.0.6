"""Case 08-matched-port: the judged quantity.

abs_r0 (judged): |r(0)|, the reflection of the beam port at the beam's own angle, for a TM beam at 20 degrees on the matched
port (COMPLEX_NEUMANN_FLOW[5] = 4, `GB_port_match` = Matched, written explicitly), EDG_1st, one cell across y, on h1
(lambda/16) and h2 (lambda/24). The exact value is 0 (the matched port is built to absorb this beam; its derivation is not included). |r(0)| =
|(U_A - U_B) / (D_A - D_B)| at delta = 0 from the run with a PEC top (A) and the run with an absorbing top (B), extracted by
`extract_r0.py` (checked once: it reproduces exactly the r(0) of the original analysis scripts, from the same outputs).
Runs: h1A, h1B, h2A, h2B (folders h1/A ... h2/B), problem S.
"""
import importlib.util
import pathlib

import numpy as np

HDIV = {"h1": 16, "h2": 24}


def _extract(case_dir):
    f = pathlib.Path(case_dir).resolve().parent.parent / "extract_r0.py"
    spec = importlib.util.spec_from_file_location("extract_r0", f)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def quantities(case_dir, run_dirs, read):
    x = _extract(case_dir)
    err, vals = {}, {}
    for h, n in HDIV.items():
        z = x.r0(run_dirs[h + "A"], run_dirs[h + "B"], n, theta_deg=20.0, comp=0, name="S")
        a = float(np.abs(z))        # not abs(z): Python's abs raises OverflowError on a complex with an infinite part (0/0 in r)
        err[h] = a
        vals[f"r0_re_{h}"], vals[f"r0_im_{h}"], vals[f"abs_r0_{h}"] = z.real, z.imag, a
    return {"abs_r0": {"e1": err["h1"], "e2": err["h2"], "pair": None, "values": vals}}
