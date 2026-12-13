"""Case 01b-p1-rows: the judged quantity (periodic-phase test P1, wave `z40`).

E_relL2: relative L2 error of ERMES's E at the 4 printed Gauss points of every tetrahedron, weighted by the
tetrahedron's volume, against the exact plane wave E = e0 exp(i k0 k.r), on both meshes (e1, e2). The pair difference
is the same norm of E_ERMES - E_fem over that of E_fem on h1, E_fem the independent solver's field (an independent finite-element
solver written for these cases, not included) stored in reference/pair_<tie>_h1.npz; the pair is the closer of `TH0` (rows conjugated, source without phase) and `TH` (the complete tie), and the closer's name is printed.

Self-contained, numpy only. ERMES's GiD ASCII results are read by the small reader below (`_read_E`), because
`ermes_read.py` had no Gauss-point vector reader when this case was written; `read` is not used.
"""
import pathlib
import re

import numpy as np

WAVE = {"theta_deg": 40, "phi_deg": 90}      # direction from +Y, and from +X towards +Z (as in the script that made the inputs)
PAIR_TIES = ['TH0', 'TH']                                    # the independent solver's ties compared with; the closer counts
F_HZ = 30e9
K0 = 2 * np.pi * F_HZ / 299792458.0
A4, B4 = (5 + 3 * 5 ** 0.5) / 20, (5 - 5 ** 0.5) / 20
GP4 = np.full((4, 4), B4) + (A4 - B4) * np.eye(4)    # ERMES's 4 points, in the element's own node order


def _mesh(d):
    """Nodes (n, 3) and 1-based tetrahedra (e, 4) from the frozen inputs P1-1.dat and P1-4.dat of folder d."""
    nodes = np.array(re.findall(r"No\[\d+\] = p\(([^,]+),([^,]+),([^)]+)\)", (d / "P1-1.dat").read_text()), float)
    tets = np.array(re.findall(r"VE\((\d+),(\d+),(\d+),(\d+),\d+\)", (d / "P1-4.dat").read_text()), int)
    return nodes, tets


def _points(nodes, tets):
    return np.einsum("qi,eid->eqd", GP4, nodes[tets - 1])


def _volume(nodes, tets):
    return np.abs(np.linalg.det(np.diff(nodes[tets - 1], axis=1))) / 6


def _wave(X):
    """The exact plane wave at points X (..., 3): e0 exp(i k0 k.r), e0 real, half s- and half p-polarised."""
    th, ph = np.radians(WAVE["theta_deg"]), np.radians(WAVE["phi_deg"])
    k = np.array([np.sin(th) * np.cos(ph), np.cos(th), np.sin(th) * np.sin(ph)])
    s = np.array([0.0, 0, 1]) if WAVE["theta_deg"] == 0 else np.cross(k, [0, 1.0, 0])
    s = s / np.linalg.norm(s)
    e = s + np.cross(k, s)
    e0 = e / np.linalg.norm(e)
    return e0 * np.exp(1j * K0 * (X @ k))[..., None]


def _read_E(path, n_tets):
    """rE + i iE at the 4 Gauss points of every tetrahedron, complex (e, 4, 3), from a GiD ASCII .post.res."""
    txt = pathlib.Path(path).read_text()
    out = {}
    for m in re.finditer(r'Result "([^"]+)" "ERMES" \S+ Vector OnGaussPoints[^\n]*\nValues\n(.*?)End Values', txt, re.S):
        v = np.array(m.group(2).split(), float)
        if v.size != n_tets * 13:
            raise ValueError(f"{path}: {m.group(1)} has {v.size} numbers, expected {n_tets * 13}")
        v = v.reshape(n_tets, 13)
        if not np.array_equal(v[:, 0], np.arange(1, n_tets + 1)):
            raise ValueError(f"{path}: element numbers are not 1..{n_tets}")
        out[m.group(1)] = v[:, 1:].reshape(n_tets, 4, 3)
    if set(out) != {"iE", "rE"}:
        raise ValueError(f"{path}: results {sorted(out)}, expected iE and rE")
    E = out["rE"] + 1j * out["iE"]
    if not np.all(np.isfinite(E)):
        raise ValueError(f"{path}: NaN or Inf in E")
    return E


def _errors(E, R, vol):
    """Relative L2 of E - R over R with the element's volume as weight, and s = <R, E> / <R, R>."""
    w = np.broadcast_to(vol[:, None, None], E.shape)
    s = np.sum(w * R.conj() * E) / np.sum(w * np.abs(R) ** 2)
    return float(np.sqrt(np.sum(w * np.abs(E - R) ** 2) / np.sum(w * np.abs(R) ** 2))), complex(s)


def quantities(case_dir, run_dirs, read):
    case_dir = pathlib.Path(case_dir)
    err, vals, fields = {}, {}, {}
    for h in ("h1", "h2"):
        nodes, tets = _mesh(case_dir / h)
        vol = _volume(nodes, tets)
        E = _read_E(pathlib.Path(run_dirs[h]) / "P1.post.res", len(tets))
        err[h], s = _errors(E, _wave(_points(nodes, tets)), vol)
        vals[f"abs_s_{h}"], vals[f"arg_s_{h}"] = abs(s), float(np.angle(s))
        vals[f"tets_{h}"] = len(tets)
        fields[h] = (E, vol)
    # the pair check, on h1 only
    E, vol = fields["h1"]
    diffs = {}
    for tie in PAIR_TIES:
        F = np.load(case_dir / "reference" / f"pair_{tie}_h1.npz")["E"].astype(np.complex128)
        diffs[tie] = _errors(E, F, vol)[0]
        vals[f"pair_{tie}"] = diffs[tie]
    best = min(diffs, key=diffs.get)
    vals["pair_tie"] = best
    print(f"[{case_dir.name}] pair difference on h1: " + ", ".join(f"{t} {v:.3g}" for t, v in diffs.items()) + f"; the closer is {best}")
    return {"E_relL2": {"e1": err["h1"], "e2": err["h2"], "pair": diffs[best], "values": vals,
                       "fields": {h: fields[h][0] for h in ("h1", "h2")}}}  # field-level CHANGED (run_suite.py)
