"""Case 8's |r(0)|, numpy only.

A numpy-only copy of the analysis scripts that made case 8's reference record (the field on a grid, its split into
up- and down-going plane waves, and the analysis at the middle angle, index 40), reading ERMES's nodal results
(S.post.msh, S.post.res, GiD ASCII) with its own small reader. It imports nothing outside this folder.

r(delta) = (U_A - U_B) / (D_A - D_B): U and D are the up- and down-going plane-wave amplitudes of the nodal E_x on the
node plane nearest mid-box in y (run A: PEC top; run B: absorbing top), over 81 angles delta in +-4/(k0 w0); r(0) is
the middle one (index 40).

    r0(folder_A, folder_B, hdiv, name="S")  ->  complex r(0)
    python extract_r0.py <folder_A> <folder_B> <hdiv>        prints r(0) and |r(0)|
"""
import pathlib
import re
import sys

import numpy as np

C0 = 299792458.0
F = 30e9
LAM = C0 / F
K0 = 2 * np.pi / LAM
W0 = 2.5 * LAM
LX_LAM, LZ_LAM = 18, 3
LY = LAM / 8
N_DELTA, I0 = 81, 40


def grid(hdiv, lx=LX_LAM):
    h = LAM / hdiv
    return h, np.linspace(0, lx * LAM, lx * hdiv + 1), np.linspace(0, LZ_LAM * LAM, LZ_LAM * hdiv + 1)


def read_nodes(path):
    """Node coordinates of S.post.msh (block between 'Coordinates' and 'End Coordinates', rows 'id x y z')."""
    lines = pathlib.Path(path).read_text().splitlines()
    i0, i1 = lines.index("Coordinates") + 1, lines.index("End Coordinates")
    c = np.array([[float(v) for v in ln.split()] for ln in lines[i0:i1]])
    assert np.all(c[:, 0].astype(int) == np.arange(1, len(c) + 1)), "node ids not contiguous"
    return c[:, 1:]


def read_E(path, n_nodes):
    """Complex nodal E from S.post.res: the vector results 'rE' and 'iE' (GiD ASCII, 6 significant digits)."""
    txt = pathlib.Path(path).read_text()
    out = {}
    for m in re.finditer(r'Result "([^"]+)" "ERMES" \S+ (Scalar|Vector) OnNodes\s*\nValues\n(.*?)End Values', txt, re.S):
        if m.group(1) in ("rE", "iE"):
            rows = np.array([[float(v) for v in ln.split()] for ln in m.group(3).strip().splitlines()])
            a = np.full((n_nodes, 3), np.nan)
            a[rows[:, 0].astype(int) - 1] = rows[:, 1:4]
            out[m.group(1)] = a
    return out["rE"] + 1j * out["iE"]


def grid_field(folder, hdiv, comp, name="S"):
    """E[:, comp] on the node plane nearest mid-box in y, as an array over (x index, z index)."""
    folder = pathlib.Path(folder)
    h, xs, zs = grid(hdiv)
    xyz = read_nodes(folder / f"{name}.post.msh")
    E = read_E(folder / f"{name}.post.res", len(xyz))
    ys = np.unique(np.round(xyz[:, 1], 12))
    y0 = ys[np.argmin(np.abs(ys - LY / 2))]
    sel = np.abs(xyz[:, 1] - y0) < 1e-9
    i = np.rint(xyz[sel, 0] / h).astype(int)
    k = np.rint(xyz[sel, 2] / h).astype(int)
    g = np.full((len(xs), len(zs)), np.nan, complex)
    g[i, k] = E[sel, comp]
    assert not np.isnan(g).any()
    return g, xs, zs


def split(g, xs, zs, theta, deltas):
    """U, D per delta from a least-squares fit over all rows."""
    kx = K0 * np.sin(theta + deltas)
    kz = K0 * np.cos(theta + deltas)
    wx = np.full(len(xs), xs[1] - xs[0])
    wx[[0, -1]] /= 2
    G = (np.exp(-1j * np.outer(kx, xs)) * wx) @ g
    U, D = (np.empty(len(deltas), complex) for _ in range(2))
    for j in range(len(deltas)):
        M = np.stack([np.exp(1j * kz[j] * zs), np.exp(-1j * kz[j] * zs)], axis=1)
        c, *_ = np.linalg.lstsq(M, G[j], rcond=None)
        U[j], D[j] = c
    return U, D


def r_of_delta(folder_A, folder_B, hdiv, theta_deg=20.0, comp=0, name="S"):
    """The whole r(delta) over the 81 angles. comp 0 = E_x (TM, the tangential field on the port), 1 = E_y (TE)."""
    sigma = 1 / (K0 * W0)
    deltas = np.linspace(-4 * sigma, 4 * sigma, N_DELTA)
    theta = np.radians(theta_deg)
    gA, xs, zs = grid_field(folder_A, hdiv, comp, name)
    gB, *_ = grid_field(folder_B, hdiv, comp, name)
    UA, DA = split(gA, xs, zs, theta, deltas)
    UB, DB = split(gB, xs, zs, theta, deltas)
    return (UA - UB) / (DA - DB)


def r0(folder_A, folder_B, hdiv, theta_deg=20.0, comp=0, name="S"):
    return complex(r_of_delta(folder_A, folder_B, hdiv, theta_deg, comp, name)[I0])


if __name__ == "__main__":
    z = r0(sys.argv[1], sys.argv[2], int(sys.argv[3]))
    print(f"r(0) = {z.real:+.10e}{z.imag:+.10e}i   |r(0)| = {abs(z):.10e}")
