"""Case 09-power-balance: P_in, P_out, P_abs of Integrals/Power_Balance.dat for the WR-90 guide filled with sigma = 0.1 S/m,
between two matched TE10 ports (0.5 W incident), against the exact 1D TE10 solution (written out
here, numpy only). Relative errors; checks B are caps. The residual P_in - P_out - P_abs is reported."""
import numpy as np

EPS0, A_, L = 8.8541878128e-12, 22.86e-3, 40e-3     # ERMES 20.0.5-era constants, as the exact solution used
F, SIGMA = 9e9, 0.1


def exact():
    w = 2 * np.pi * F
    k0, kc = w / 299792458.0, np.pi / A_
    kz0 = np.sqrt(k0**2 - kc**2)
    kz = np.sqrt(k0**2 * (1 + 1j * SIGMA / (w * EPS0)) - kc**2 + 0j)
    M = np.array([[1j * (kz + kz0), 1j * (kz0 - kz)],
                  [1j * (kz - kz0) * np.exp(1j * kz * L), -1j * (kz + kz0) * np.exp(-1j * kz * L)]])
    A, B = np.linalg.solve(M, [2j * kz0, 0])

    def P(z):
        E = A * np.exp(1j * kz * z) + B * np.exp(-1j * kz * z)
        dE = 1j * kz * (A * np.exp(1j * kz * z) - B * np.exp(-1j * kz * z))
        return float(0.5 * np.imag(np.conj(E) * dE) / kz0)
    return {"P_in": P(0), "P_out": P(L), "P_abs": P(0) - P(L)}


def quantities(case_dir, run_dirs, read):
    ex = exact()
    pb = {h: read.read_power_balance(run_dirs[h] / "Integrals" / "Power_Balance.dat") for h in ("h1", "h2")}
    out = {}
    for k in ("P_in", "P_out", "P_abs"):
        e = {h: abs(pb[h][f"{k}_W"] - ex[k]) / ex[k] for h in pb}
        out[k] = {"e1": e["h1"], "e2": e["h2"], "pair": None, "values": {f"{k}_{h}": pb[h][f"{k}_W"] for h in pb}}
    out["residual"] = {"values": {f"residual_{h}": pb[h]["P_in_W"] - pb[h]["P_out_W"] - pb[h]["P_abs_W"] for h in pb},
                       "note": "bookkeeping: zero by construction"}
    out["S_all"] = {"values": {h: {s: dict(v) for s, v in read.parse_info(run_dirs[h] / "T1.info")["S"].items()} for h in pb}}
    return out
