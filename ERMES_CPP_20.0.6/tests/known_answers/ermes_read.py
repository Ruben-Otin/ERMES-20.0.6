"""ERMES output reader for the known-answer test suite. Python 3 and numpy only.

Reads what ERMES 20.0.x writes into a run folder:
  <name>.info              the screen log: S-parameters, problem size, "Measured peak memory", the last line
  Integrals/Power_Balance.dat   P_in, P_out, P_abs (4 columns in 20.0.6; a file with more columns is read by its first 4)
  <name>.post.msh / .post.res   GiD ASCII results, at the nodes (OnNodes) or at the Gauss points (OnGaussPoints)
  <name>-4.dat             the volume elements, one `VE(...)` line per tetrahedron (count_tets)
Numbers in .post.res have six significant digits (GiD's %g); in .info, |S| has seven and arg S 1e-6 rad.
"""
import hashlib
import math
import pathlib
import re

import numpy as np

_S = re.compile(r"\|(S\d\d)\| = (\S+) dB \[ (\S+), (\S+) rad \]")


def wrap(x):
    """An angle (or an array of them) wrapped to [-pi, pi)."""
    return (np.asarray(x) + np.pi) % (2 * np.pi) - np.pi


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def last_line(path):
    """Last non-empty line of a text file, stripped; None if the file does not exist."""
    p = pathlib.Path(path)
    if not p.exists():
        return None
    lines = [s.strip() for s in p.read_text(errors="replace").splitlines() if s.strip()]
    return lines[-1] if lines else ""


def parse_info(path):
    """The .info file as a dict: S = {"S11": {"abs", "arg_rad", "dB"}, ...} (the last frequency printed),
    S_all (every frequency), unknowns, finished (True if "ERMES analysis finished."), last_line, peak_mem_gb
    (the line "Measured peak memory = x GB" of 20.0.6, else None). Raises FileNotFoundError if the file is missing."""
    txt = pathlib.Path(path).read_text(errors="replace")
    S_all = []
    for block in re.split(r"-{20,}\s*\nFrequency:", txt)[1:]:
        S_all.append({n: {"dB": float(db), "abs": float(a), "arg_rad": float(ph)}
                      for n, db, a, ph in _S.findall(block)})
    S = S_all[-1] if S_all else {}
    m = re.search(r"Problem size\s*:\s*(\d+)", txt)
    pm = re.search(r"Measured peak memory = (\S+) GB", txt)
    return {"S": S, "S_all": S_all, "unknowns": int(m.group(1)) if m else None,
            "finished": "ERMES analysis finished" in txt, "last_line": last_line(path),
            "peak_mem_gb": float(pm.group(1)) if pm else None}


def s_complex(info, name):
    """S as a complex number, from the printed |S| and arg S."""
    s = info["S"][name]
    return s["abs"] * np.exp(1j * s["arg_rad"])


def read_power_balance(path):
    """Integrals/Power_Balance.dat, last row: {"f_Hz", "P_in_W", "P_out_W", "P_abs_W", "n_rows", "n_columns"}.
    Raises FileNotFoundError if the file is not there (20.0.5 does not write it)."""
    rows = np.loadtxt(path, comments="#", ndmin=2)
    r = rows[-1]
    return {"f_Hz": float(r[0]), "P_in_W": float(r[1]), "P_out_W": float(r[2]), "P_abs_W": float(r[3]),
            "n_rows": int(len(rows)), "n_columns": int(rows.shape[1])}


def count_tets(run_dir, problem):
    """Number of tetrahedra in the run's input: the `VE(` lines of <problem>-4.dat; None if the file is missing."""
    f = pathlib.Path(run_dir) / f"{problem}-4.dat"
    if not f.exists():
        return None
    with open(f, errors="replace") as fh:
        return sum(1 for line in fh if line.startswith("VE("))


def read_post_msh(path):
    """(nodes (n, 3), tets (m, 4) one-based, materials (m,) or None) of <name>.post.msh."""
    lines = pathlib.Path(path).read_text().splitlines()
    i0, i1 = lines.index("Coordinates") + 1, lines.index("End Coordinates")
    coords = np.array([[float(v) for v in ln.split()] for ln in lines[i0:i1]])
    j0, j1 = lines.index("Elements") + 1, lines.index("End Elements")
    elems = np.array([[int(v) for v in ln.split()] for ln in lines[j0:j1]])
    return coords[:, 1:], elems[:, 1:5], (elems[:, 5] if elems.shape[1] > 5 else None)


_RES = re.compile(r'Result "([^"]+)" "ERMES" (\S+) (Scalar|Vector) (OnNodes|OnGaussPoints)(?: "([^"]+)")?\s*\nValues\n(.*?)End Values',
                  re.S)
_GP = re.compile(r'GaussPoints "([^"]+)" ElemType \w+\s*\nNumber Of Gauss Points:\s*(\d+)')


def read_post_res(path):
    """GiD ASCII results. Returns {result name: {"where": "OnNodes" or "OnGaussPoints", "gp": name or None,
    "ids": (n,) ints, "data": array}}. data is (n_nodes, ncomp) for OnNodes, (n_elements, n_gauss, ncomp) for
    OnGaussPoints, in the order ERMES wrote them (element order; the Gauss points as ERMES numbers them).
    Complex fields come as "rE" and "iE": use complex_field."""
    txt = pathlib.Path(path).read_text()
    ngp = {m.group(1): int(m.group(2)) for m in _GP.finditer(txt)}
    out = {}
    for m in _RES.finditer(txt):
        name, _, kind, where, gp, body = m.groups()
        nc = 3 if kind == "Vector" else 1
        v = np.array(body.split(), dtype=float)
        if where == "OnNodes":
            a = v.reshape(-1, 1 + nc)
            out[name] = {"where": where, "gp": None, "ids": a[:, 0].astype(int), "data": a[:, 1:]}
        else:
            ng = ngp[gp]
            a = v.reshape(-1, 1 + ng * nc)
            out[name] = {"where": where, "gp": gp, "ids": a[:, 0].astype(int), "data": a[:, 1:].reshape(len(a), ng, nc)}
    return out


def complex_field(res, name):
    """rName + 1j iName from read_post_res's dict ("E" for rE and iE). Same shape as the data arrays.
    Raises ValueError unless the two blocks are on the same kind of point (nodes or Gauss points, the same Gauss-point
    set), carry the same node or element numbers in the same order, and have the same shape (no broadcasting)."""
    re_, im_ = res["r" + name], res["i" + name]
    for k in ("where", "gp"):
        if re_[k] != im_[k]:
            raise ValueError(f"r{name} and i{name} differ in {k}: {re_[k]} vs {im_[k]}")
    if re_["data"].shape != im_["data"].shape or not np.array_equal(re_["ids"], im_["ids"]):
        raise ValueError(f"r{name} and i{name} differ in their numbers or shape: {re_['data'].shape} vs {im_['data'].shape}")
    return re_["data"] + 1j * im_["data"]


def finite(x):
    """True if every number in a nested dict/list/array/scalar is finite (strings and None pass)."""
    if isinstance(x, dict):
        return all(finite(v) for v in x.values())
    if isinstance(x, (list, tuple)):
        return all(finite(v) for v in x)
    if isinstance(x, (float, int, np.floating, np.integer, complex, np.ndarray)):
        return bool(np.all(np.isfinite(x)))
    return True


def rel_l2(a, b, weights=None):
    """Relative L2 norm of a - b over b (optionally volume-weighted); arrays of equal shape."""
    d, r = np.abs(np.asarray(a) - np.asarray(b)) ** 2, np.abs(np.asarray(b)) ** 2
    if weights is not None:
        w = np.asarray(weights, float).reshape(-1, *([1] * (d.ndim - 1)))
        d, r = d * w, r * w
    return math.sqrt(d.sum() / r.sum())
