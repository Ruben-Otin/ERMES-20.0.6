"""Case 11-wedge-vacuum: the judged quantity (one toroidal mode through imported element matrices).

E_relL2: relative L2 error of ERMES's Et (E = exp(i n phi) Et, n = 65) at the 4 printed Gauss points of every tetrahedron,
weighted by the tetrahedron's volume, against the exact vacuum wave (reference/exact_h1.npz, exact_h2.npz: Et at ERMES's
points from the exact solution, complex64, with the volumes), on h1 (8 cells per wavelength) and h2 (16). The pair
difference is the same norm of E_ERMES - E_fem over that of E_fem on h1, E_fem the field of an independent wedge solver (not included)
at the same points (reference/pair_h1.npz). Numpy only; ERMES's GiD results are read with `read` (ermes_read.py).
"""
import pathlib

import numpy as np


def _E(run_dir, read, n_tets):
    res = read.read_post_res(pathlib.Path(run_dir) / "W.post.res")
    if res["rE"]["where"] != "OnGaussPoints" or res["rE"]["data"].shape != (n_tets, 4, 3):
        raise ValueError(f"E is not (tetrahedra, 4 Gauss points, 3): {res['rE']['data'].shape}")
    if not np.array_equal(res["rE"]["ids"], np.arange(1, n_tets + 1)):
        raise ValueError("element numbers are not 1..n")
    E = read.complex_field(res, "E")
    if not np.all(np.isfinite(E)):
        raise ValueError("NaN or Inf in E")
    return E


def _errors(E, R, vol):
    """Relative L2 of E - R over R, the element's volume as weight."""
    w = np.broadcast_to(vol[:, None, None], E.shape)
    return float(np.sqrt(np.sum(w * np.abs(E - R) ** 2) / np.sum(w * np.abs(R) ** 2)))


def quantities(case_dir, run_dirs, read):
    ref = pathlib.Path(case_dir) / "reference"
    err, vals, E1, vol1, Es = {}, {}, None, None, {}
    for h in ("h1", "h2"):
        z = np.load(ref / f"exact_{h}.npz")
        R, vol = z["E"].astype(np.complex128), z["vol"]
        E = _E(run_dirs[h], read, len(vol))
        err[h] = _errors(E, R, vol)
        vals[f"err_{h}"] = err[h]
        Es[h] = E
        if h == "h1":
            E1, vol1 = E, vol
    F = np.load(ref / "pair_h1.npz")["E"].astype(np.complex128)
    pair = _errors(E1, F, vol1)
    vals["pair_h1"] = pair
    return {"E_relL2": {"e1": err["h1"], "e2": err["h2"], "pair": pair, "values": vals,
                       "fields": Es}}  # field-level CHANGED (run_suite.py)
