"""Case 07-t5-power: the judged and reported quantities.

P_in_relerr (judged): |P_in / P_beam - 1| for P_in the net power through the source face, the last row of
Integrals/Power_Balance.dat, and P_beam = pi w0^2 E0^2 / (4 eta0) the Gaussian beam's power (w0 = 1.5 lambda, E0 = 1 V/m,
30 GHz, eta0 = 376.730313668 ohm, as in the script that made the reference). Errors on h1 (lambda/2.5) and h2
(lambda/3). Its order is reported, not judged (pre-asymptotic); the cap on e2 is the check.

abs_s (reported): the box field's best complex scale s of E_x against the paraxial beam over the inner region
(r < 1.5 w(z), z < 3 lambda - lambda/2), nodes weighted equally and by lumped volume, as in the analysis
of the reference record. |s| - 1 is 2.8 to 3.5 % at lambda/6 and does not converge on these meshes: it is not judged.

Self-contained apart from the reader module `read` (ermes_read.py), numpy only.
"""
import pathlib

import numpy as np

C0 = 299792458.0
F = 30e9
LAM = C0 / F
K = 2 * np.pi / LAM
W0 = 1.5 * LAM
ZR = np.pi * W0 ** 2 / LAM
LX, LY, LZ = 6 * LAM, 6 * LAM, 3 * LAM
X0, Y0 = LX / 2, LY / 2
E0 = 1.0
ETA0 = 376.730313668
P_BEAM = np.pi * W0 ** 2 * E0 ** 2 / (4 * ETA0)


def _analytic(xyz):
    """The paraxial fundamental Gaussian beam's E_x (e^{-i w t}), the analytic paraxial beam."""
    x, y, z = xyz[:, 0] - X0, xyz[:, 1] - Y0, xyz[:, 2]
    r2 = x ** 2 + y ** 2
    w = W0 * np.sqrt(1 + (z / ZR) ** 2)
    inv_R = z / (z ** 2 + ZR ** 2)
    return E0 * W0 / w * np.exp(-r2 / w ** 2) * np.exp(1j * (K * z + K * r2 * inv_R / 2 - np.arctan(z / ZR)))


def _scale(folder, read):
    """|s| (nodes equally weighted) and |s|_vol (lumped-volume weights) of the box field against the paraxial beam."""
    folder = pathlib.Path(folder)
    xyz, tets, _ = read.read_post_msh(folder / "T5.post.msh")
    res = read.read_post_res(folder / "T5.post.res")
    E = read.complex_field(res, "E")
    if res["rE"]["where"] != "OnNodes":
        raise ValueError("E is not at the nodes")
    T = tets - 1
    v = xyz[T]
    vol = np.abs(np.einsum("ij,ij->i", np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), v[:, 3] - v[:, 0])) / 6
    wn = np.zeros(len(xyz))
    np.add.at(wn, T.ravel(), np.repeat(vol / 4, 4))
    Ea = _analytic(xyz)
    x, y, z = xyz[:, 0] - X0, xyz[:, 1] - Y0, xyz[:, 2]
    w = W0 * np.sqrt(1 + (z / ZR) ** 2)
    inner = (x ** 2 + y ** 2 < (1.5 * w) ** 2) & (z < LZ - LAM / 2)
    a, b = E[inner, 0], Ea[inner]
    s = (np.conj(b) @ a) / (np.conj(b) @ b)
    wi = wn[inner]
    s_vol = (np.conj(b) @ (wi * a)) / (np.conj(b) @ (wi * b))
    return float(abs(s)), float(abs(s_vol))


def quantities(case_dir, run_dirs, read):
    err, vals, rep = {}, {}, {}
    for h in ("h1", "h2"):
        d = pathlib.Path(run_dirs[h])
        pb = read.read_power_balance(d / "Integrals" / "Power_Balance.dat")
        err[h] = abs(pb["P_in_W"] / P_BEAM - 1)
        vals[f"P_in_W_{h}"] = pb["P_in_W"]
        vals[f"P_out_W_{h}"] = pb["P_out_W"]
        vals[f"P_abs_W_{h}"] = pb["P_abs_W"]
        vals[f"P_in_over_beam_{h}"] = pb["P_in_W"] / P_BEAM
        rep[f"abs_s_{h}"], rep[f"abs_s_vol_{h}"] = _scale(d, read)
    vals["P_beam_W"] = P_BEAM
    return {"P_in_relerr": {"e1": err["h1"], "e2": err["h2"], "pair": None, "values": vals,
                            "note": "order reported, not judged (pre-asymptotic)"},
            "abs_s": {"values": rep, "note": f"|s| {rep['abs_s_h1']:.4f}, {rep['abs_s_h2']:.4f} (h1, h2), not judged"}}
