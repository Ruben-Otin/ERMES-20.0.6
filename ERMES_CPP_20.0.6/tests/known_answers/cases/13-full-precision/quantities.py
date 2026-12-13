"""Case 13-full-precision: ERMES's printed E carries every digit of the double.

The run is case 01a's (P1, wave `normal`, EDG_2nd, h1 and h2), on the same frozen inputs. Its judged quantity,
E_full_precision, has case 01a's errors against the exact plane wave (e1, e2; check A as in 01a), and as its pair the
relative L2 difference, volume-weighted, of ERMES's E at the 4 printed Gauss points of h1 against an independent
solver's field stored in complex128 (`reference/pair128_h1.npz`: the independent solver of case 01a on ERMES 20.0.6's
constants, k = omega sqrt(mu0 eps0)). delta = 1e-11.

With six printed digits (the 20.0.6 release) the pair is 5.5e-7, all of it printing, and check B fails; with 17 (the
full-precision change) it was 9.8e-14. Reported beside it: the significant digits of every real in the rE and iE
blocks of h1's P1.post.res (median and minimum; trailing zeros are dropped by %g and %.17g alike, so the minimum is
below the median).

The mesh, plane-wave and reader helpers are case 01a's (`../01a-p1-zero/quantities.py`), loaded by path.
"""
import importlib.util
import pathlib
import re

import numpy as np

_HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("quantities_01a_for_13", _HERE.parent / "01a-p1-zero" / "quantities.py")
p1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p1)

_NUM = re.compile(r"[-+]?(\d*)\.?(\d*)(?:[eE][-+]?\d+)?$")


def digits(token):
    """Significant digits of a printed real: the digits from the first non-zero one to the last non-zero one."""
    m = _NUM.match(token)
    if not m:
        raise ValueError(f"not a real: {token!r}")
    s = (m.group(1) + m.group(2)).lstrip("0").rstrip("0")
    return max(len(s), 1)


def printed_digits(path):
    """Digits of every real in the rE and iE Gauss-point blocks of a GiD ASCII .post.res (element numbers excluded)."""
    txt = pathlib.Path(path).read_text()
    out = []
    for m in re.finditer(r'Result "(rE|iE)" "ERMES" \S+ Vector OnGaussPoints[^\n]*\nValues\n(.*?)End Values', txt, re.S):
        for line in m.group(2).splitlines():
            tok = line.split()
            if len(tok) == 4:       # the first line of an element: its number, then the first point's 3 components
                tok = tok[1:]
            elif len(tok) != 3:
                raise ValueError(f"{path}: a line of {len(tok)} numbers in the {m.group(1)} block")
            out += [digits(t) for t in tok]
    if not out:
        raise ValueError(f"{path}: no rE or iE block")
    return np.array(out)


def quantities(case_dir, run_dirs, read):
    case_dir = pathlib.Path(case_dir)
    err, vals, E1, vol1 = {}, {}, None, None
    for h in ("h1", "h2"):
        nodes, tets = p1._mesh(case_dir / h)
        vol = p1._volume(nodes, tets)
        E = p1._read_E(pathlib.Path(run_dirs[h]) / "P1.post.res", len(tets))
        err[h], _ = p1._errors(E, p1._wave(p1._points(nodes, tets)), vol)
        if h == "h1":
            E1, vol1 = E, vol
    F = np.load(case_dir / "reference" / "pair128_h1.npz")["E"]
    if F.dtype != np.complex128 or F.shape != E1.shape:
        raise ValueError(f"pair128_h1.npz: {F.dtype} {F.shape}, expected complex128 {E1.shape}")
    pair = p1._errors(E1, F, vol1)[0]
    d = printed_digits(pathlib.Path(run_dirs["h1"]) / "P1.post.res")
    vals.update(pair128=pair, digits_median=float(np.median(d)), digits_min=int(d.min()), n_reals=int(d.size))
    note = (f"printed digits on h1: median {vals['digits_median']:g}, minimum {vals['digits_min']} "
            f"({d.size} reals); pair against complex128 {pair:.2e}")
    return {"E_full_precision": {"e1": err["h1"], "e2": err["h2"], "pair": pair, "values": vals, "note": note}}
