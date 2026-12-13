"""Case 12-wedge-plasma: the judged quantities (the wedge of case 11 in a magnetised cold plasma).

E_relL2_<case> for <case> in cyl, cut, rz (each judged): relative L2 error of ERMES's Et (E = exp(i n phi) Et, n = 65) at the
4 printed Gauss points of every tetrahedron, volume-weighted, against the exact field of the magnetised cold-plasma wedge
(reference/exact_<case>_h1.npz, _h2.npz: the exact solution, complex64, with the volumes; cyl and cut: a system of
four ODEs in R, rz: the vacuum wave made a solution by a volume source; residuals 1e-12, recorded when the references were made), on h1 (8
cells per wavelength) and h2 (16). Pair: the same norm of E_ERMES - E_fem over E_fem on h1, E_fem an independent
wedge solver's field (not included) (reference/pair_<case>_h1.npz). Runs: h1_cyl ... h2_rz (folders h1/cyl ... h2/rz), problem W.
Numpy only; ERMES's GiD results are read with `read` (ermes_read.py).
"""
import pathlib

import numpy as np

CASES = ("cyl", "cut", "rz")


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
    w = np.broadcast_to(vol[:, None, None], E.shape)
    return float(np.sqrt(np.sum(w * np.abs(E - R) ** 2) / np.sum(w * np.abs(R) ** 2)))


def quantities(case_dir, run_dirs, read):
    ref = pathlib.Path(case_dir) / "reference"
    out = {}
    for c in CASES:
        err, vals, Es = {}, {}, {}
        for h in ("h1", "h2"):
            z = np.load(ref / f"exact_{c}_{h}.npz")
            R, vol = z["E"].astype(np.complex128), z["vol"]
            E = _E(run_dirs[f"{h}_{c}"], read, len(vol))
            err[h] = _errors(E, R, vol)
            Es[h] = E
            vals[f"err_{h}"] = err[h]
            if h == "h1":
                F = np.load(ref / f"pair_{c}_h1.npz")["E"].astype(np.complex128)
                vals["pair_h1"] = _errors(E, F, vol)
        out[f"E_relL2_{c}"] = {"e1": err["h1"], "e2": err["h2"], "pair": vals["pair_h1"], "values": vals,
                              "fields": Es}  # field-level CHANGED (run_suite.py)
    return out
