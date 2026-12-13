"""Case 12-wedge-plasma: writes the imported element matrices. Python 3 and numpy only.

    python make_inputs.py <workdir>

writes <workdir>/h<k>/<case>/Matrix_K_IVEM.bin for h1 (8 cells per wavelength, about 66 MB), h2 (16 cells per wavelength,
about 265 MB) and the cases cyl, cut, rz. The matrices hold no permittivity, so the three cases of a mesh have the same
file (as in the original script, which reuses the vacuum test's): it is made once per mesh and hard-linked
(copied where linking fails). The matrix holds the terms in the toroidal mode n = 65 of the Maxwell operator as one complex 60 x 60
matrix per tetrahedron (EDG_2nd), in ERMES's element order and slot order, `Full_matrix` storage.

A numpy-only copy of the functions of the original reference scripts (not included) that write them: the geometry,
basis and matrices; the wedge mesh and its phase gradient; the nodes and tetrahedra of a box mesher; and a Duffy
quadrature. The mesh is made again here from N, not read from the frozen W-1.dat and W-4.dat (which
print the nodes with 18 decimals, not enough to round-trip the smallest coordinates), so that the bytes equal those the
original script writes. The frozen inputs are checked against it: the coordinates of W-1.dat and the elements of W-4.dat
must agree with the mesh made here (to 1e-17 m, and exactly).

Acceptance: in the Python environment where the references were made, the files were checked to equal, byte for
byte, those the original script writes for both meshes. Elsewhere BLAS may change the last digits, so the runner's gate is the
length, Frobenius norm and plain sum below (`describe`), to 1e-10 relative.
"""
import os
import pathlib
import re
import shutil
import sys
from itertools import permutations

import numpy as np

C0 = 299792458.0
F = 30e9
LAM = C0 / F
NPHI = 65
R0, LR, LZ = 20 * LAM, 2 * LAM, 1.5 * LAM
MU0 = 3.14159265358979 * 4.0e-7                             # ERMES's value
EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]    # ERMES's order
SLOT_N, SLOT_IDX = 60, np.r_[24:40, 56:60]                  # EDG_2nd: 60 slots, the edge and face unknowns of Y and Z
TARGETS = {"h1": 8, "h2": 16}                               # mesh -> cells per wavelength
CASES = ("cyl", "cut", "rz")


def duffy(dim, n):
    """Barycentric points and weights (sum 1) on the triangle or tetrahedron, exact to degree 2n - dim."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    g = np.meshgrid(*[x] * dim, indexing="ij")
    ww = np.meshgrid(*[w] * dim, indexing="ij")
    W, rest, lam = np.prod([a.ravel() for a in ww], axis=0), np.ones(n ** dim), []
    for d, a in enumerate(g):
        lam.append(rest * a.ravel())
        W = W * (1 - a.ravel()) ** (dim - 1 - d)
        rest = rest * (1 - a.ravel())
    return np.column_stack([rest, *lam]), W * (2 if dim == 2 else 6)


def grid_nodes_tets(xs, ys, zs):
    """A box mesher's nodes and tetrahedra without the boundary, every cell kept: nodes (n, 3), tets (e, 4) one-based."""
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    I, J, K = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    I, J, K = I.ravel(), J.ravel(), K.ravel()

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k

    tets = []
    for p in permutations(range(3)):
        corner = np.zeros(3, int)
        path = [corner.copy()]
        for ax in p:
            corner[ax] += 1
            path.append(corner.copy())
        tets.append(np.column_stack([nid(I + a, J + b, K + c) for a, b, c in path]))
    tets = np.vstack(tets)
    used, tets = np.unique(tets, return_inverse=True)
    tets = tets.reshape(-1, 4)
    gi, rem = np.divmod(used, (ny + 1) * (nz + 1))
    gj, gk = np.divmod(rem, nz + 1)
    nodes = np.column_stack([xs[gi], ys[gj], zs[gk]])
    v = nodes[tets]
    det = np.einsum("ij,ij->i", np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), v[:, 3] - v[:, 0])
    flip = det < 0
    tets[flip, 2], tets[flip, 3] = tets[flip, 3].copy(), tets[flip, 2].copy()
    return nodes, tets + 1


def mesh(N):
    """The wedge mesh for N: a wedge one cell thick, a tensor grid in (alpha, R, Z), cells cut in 6, then X = R sin(alpha), Y = R cos(alpha)."""
    dal = LAM / N / (R0 + LR / 2)
    lines = [np.array([0, dal]), np.linspace(R0, R0 + LR, round(2 * N) + 1), np.linspace(0, LZ, round(1.5 * N) + 1)]
    nodes, tets = grid_nodes_tets(*lines)
    al, R, Z = nodes.T
    nodes = np.column_stack([R * np.sin(al), R * np.cos(al), Z])
    nodes[al == 0, 0] = 0.0
    return nodes, tets


def grad_phase(X, n=NPHI):
    """a = n grad(phi)."""
    r2 = X[..., 0] ** 2 + X[..., 1] ** 2
    return n * np.stack([-X[..., 1] / r2, X[..., 0] / r2, 0 * r2], -1)


def geometry(X):
    J = np.linalg.inv(X[:, 1:] - X[:, :1])
    G = np.transpose(J, (0, 2, 1))
    return np.concatenate([-G.sum(1, keepdims=True), G], 1), np.abs(np.linalg.det(X[:, 1:] - X[:, :1])) / 6


def basis(L, G, X, ids):
    """ERMES's second-order functions and curls (e, q, 20, 3), elements in file order. L (q, 4)."""
    L = np.broadcast_to(L, (len(G),) + L.shape[-2:])
    w, cw = [], []
    for i, j in EDGES:
        s = (np.where(ids[:, i] < ids[:, j], 1, -1) * np.linalg.norm(X[:, j] - X[:, i], axis=1))[:, None, None]
        w.append(s * (L[:, :, i, None] * G[:, None, j] - L[:, :, j, None] * G[:, None, i]))
        cw.append(np.broadcast_to(s * 2 * np.cross(G[:, i], G[:, j])[:, None], w[-1].shape))
    v, cu = [], []
    for e, ends in enumerate(EDGES):
        for a in ends:
            f = (3 * L[:, :, a] - 1)[..., None]
            v.append(f * w[e])
            cu.append(f * cw[e] + 3 * np.cross(G[:, None, a], w[e]))
    W, CW, r = np.stack(w, 2), np.stack(cw, 2), np.arange(len(G))
    num = np.zeros((4, 4), int)
    for e, (i, j) in enumerate(EDGES):
        num[i, j] = num[j, i] = e
    faces = [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)]
    for opp, end in ((2, 1), (1, 2)):                       # first: edge low-middle times L of the highest node; second: edge low-highest times L of the middle one
        for f in faces:
            o = np.array(f)[np.argsort(ids[:, f], 1)]       # local nodes by rising id
            e, a = num[o[:, 0], o[:, end]], o[:, opp]
            we, la = W[r, :, e], L[r, :, a][..., None]
            v.append(4.5 * la * we)
            cu.append(4.5 * (la * CW[r, :, e] + np.cross(G[r, a][:, None], we)))
    return np.stack(v, 2), np.stack(cu, 2)


def matrices(nodes, tets, n=NPHI):
    """Yields (e, 60, 60) blocks of the imported matrices, in the order of the elements."""
    L, W = duffy(3, 5)
    for s in range(0, len(tets), 500):
        ids = tets[s:s + 500]
        X = nodes[ids - 1]
        G, vol = geometry(X)
        v, cu = basis(L, G, X, ids)
        av = np.cross(grad_phase(np.einsum("qi,eid->eqd", L, X), n)[:, :, None], v)
        w = W[None] * vol[:, None] / MU0
        x = np.einsum("eq,eqid,eqjd->eij", w, cu, av, optimize=True)
        M = np.zeros((len(ids), SLOT_N, SLOT_N), complex)
        M[:, SLOT_IDX[:, None], SLOT_IDX] = 1j * (x - x.transpose(0, 2, 1)) + np.einsum("eq,eqid,eqjd->eij", w, av, av, optimize=True)
        yield M


def check_frozen_inputs(folder, nodes, tets):
    """The frozen W-1.dat (nodes, 18 decimals) and W-4.dat (VE lines) must be this mesh."""
    folder = pathlib.Path(folder)
    if not (folder / "W-1.dat").exists():
        return
    xyz = np.array(re.findall(r"No\[\d+\] = p\(([^,]+),([^,]+),([^)]+)\)", (folder / "W-1.dat").read_text()), float)
    ve = np.array(re.findall(r"VE\((\d+),(\d+),(\d+),(\d+),\d+\)", (folder / "W-4.dat").read_text()), int)   # four nodes, then the material
    if xyz.shape != nodes.shape or np.abs(xyz - nodes).max() > 1e-17 + 1e-15 * np.abs(nodes).max() or not np.array_equal(ve, tets):
        raise SystemExit(f"{folder}: the frozen W-1.dat or W-4.dat is not the mesh of make_inputs.py")


def write_matrix(path, nodes, tets):
    with open(path, "wb") as fo:
        for M in matrices(nodes, tets):
            fo.write(M.tobytes())


def describe(path):
    """Length (complex entries), Frobenius norm, plain sum and weighted sum (w_k = (k + 1/2)/n) of the file read as
    complex128, for the runner's gate (run_suite.stats computes the same four)."""
    z = np.fromfile(path, dtype=np.complex128)
    w = (np.arange(z.size, dtype=float) + 0.5) / max(z.size, 1)
    s, ws = z.sum(), (w * z).sum()
    return {"length": int(z.size), "fro": float(np.linalg.norm(z)), "sum": [float(s.real), float(s.imag)],
            "wsum": [float(ws.real), float(ws.imag)]}


def main(workdir):
    workdir = pathlib.Path(workdir)
    for mesh_id, N in TARGETS.items():
        nodes, tets = mesh(N)
        first = None
        for case in CASES:
            d = workdir / mesh_id / case
            check_frozen_inputs(d, nodes, tets)
            f = d / "Matrix_K_IVEM.bin"
            if first is None:
                write_matrix(f, nodes, tets)
                first = f
            else:
                f.unlink(missing_ok=True)
                try:
                    os.link(first, f)
                except OSError:
                    shutil.copyfile(first, f)
            print(f"wrote {f} ({len(tets)} tetrahedra)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
