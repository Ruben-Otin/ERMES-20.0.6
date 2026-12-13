"""Case 03-stage1: B2 (lossy narrow walls, 100 mm, 10 GHz): relative error of alpha = -ln(|S21| lossy / |S21| lossless) / L
against the alpha with the guide's ends; B3 (dielectric slab eps_r = 2.2, 9 GHz): error of arg S21 against the exact two-line
formula (exact_b3 below). Pair: the independent solver's port with areas (ports.robin.S11_area, S21_area)."""
import json

import numpy as np

A_, B_ = 22.86e-3, 10.16e-3
EPS0, MU0 = 8.8541878176e-12, 3.14159265358979 * 4.0e-7     # ERMES's constants, as the exact formula used
C0 = 1 / np.sqrt(EPS0 * MU0)
MESH = {"h1": 4, "h2": 2}
L_B2 = 0.1


def beta_te10(f, eps_r=1.0):
    return np.sqrt(eps_r * (2 * np.pi * f / C0) ** 2 - (np.pi / A_) ** 2)


def exact_b3(f=9e9, L=40e-3, eps_r=2.2, z1=12e-3, z2=22e-3):
    """S11, S21 of the full-cross-section slab (TE10 scatters into TE10 only), exact."""
    b0, b1 = beta_te10(f), beta_te10(f, eps_r)
    rho = (b0 - b1) / (b0 + b1)
    p = np.exp(1j * b1 * (z2 - z1))
    den = 1 - rho**2 * p**2
    return rho * (1 - p**2) / den * np.exp(2j * b0 * z1), (1 - rho**2) * p / den * np.exp(1j * b0 * (L - (z2 - z1)))


def _c(d):
    return complex(d["re"], d["im"])


def _ports(case_dir, c, h, v):
    return json.loads((case_dir / "reference" / f"{c}_h{MESH[h]}_p2_{v}.json").read_text())["ports"]["robin"]


def quantities(case_dir, run_dirs, read):
    case = json.loads((case_dir / "case.json").read_text())
    q = {x["name"]: x for x in case["quantities"]}
    alpha_ref = q["alpha_B2"]["reference"]
    s11_b3, s21_b3 = exact_b3()
    assert abs(np.angle(s21_b3) - q["argS21_B3"]["reference"]) < 1e-12
    info, ports, S = {}, {}, {}
    for h in ("h1", "h2"):
        for run, c, v in (("b2-lossless", "B2", "PEC"), ("b2-lossy", "B2", "IBC"), ("b3", "B3", "PEC")):
            info[h, run] = read.parse_info(run_dirs[f"{h}-{run}"] / "WG.info")
            ports[h, run] = _ports(case_dir, c, h, v)
    pair, diff, e_alpha, e_arg, vals = {"b2": 0.0, "b3": 0.0}, {}, {}, {}, {}
    for h in ("h1", "h2"):
        a = -np.log(info[h, "b2-lossy"]["S"]["S21"]["abs"] / info[h, "b2-lossless"]["S"]["S21"]["abs"]) / L_B2
        e_alpha[h] = abs(float(a) - alpha_ref) / alpha_ref
        e_arg[h] = abs(float(read.wrap(info[h, "b3"]["S"]["S21"]["arg_rad"] - np.angle(s21_b3))))
        vals[h] = {"alpha": float(a), "B3_argS21": info[h, "b3"]["S"]["S21"]["arg_rad"], "B3_absS11": info[h, "b3"]["S"]["S11"]["abs"]}
        for run in ("b2-lossless", "b2-lossy", "b3"):
            key = "b3" if run == "b3" else "b2"
            pair[key] = float(np.max([pair[key]] + [abs(read.s_complex(info[h, run], s) - _c(ports[h, run][f"{s}_area"])) for s in ("S11", "S21")]))  # np.max keeps a NaN
            diff[h, run] = max(abs(_c(ports[h, run][f"{s}_area"]) - _c(ports[h, run][f"{s}_noarea"])) for s in ("S11", "S21"))
    dtxt = ", ".join(f"{h} {r}: {diff[h, r]:.1e}" for h in ("h1", "h2") for r in ("b2-lossless", "b2-lossy", "b3"))
    allS = {f"{h}-{r}": {s: dict(info[h, r]["S"][s]) for s in ("S11", "S21")} for h in ("h1", "h2") for r in ("b2-lossless", "b2-lossy", "b3")}
    return {"alpha_B2": {"e1": e_alpha["h1"], "e2": e_alpha["h2"], "pair": float(pair["b2"]),
                         "values": {"alpha_h1": vals["h1"]["alpha"], "alpha_h2": vals["h2"]["alpha"]},
                         "note": f"port-sum difference with minus without areas (independent solver) {dtxt}"},
            "argS21_B3": {"e1": e_arg["h1"], "e2": e_arg["h2"], "pair": float(pair["b3"]),
                          "values": {"argS21_h1": vals["h1"]["B3_argS21"], "argS21_h2": vals["h2"]["B3_argS21"]}},
            "absS11_B3": {"values": {"absS11_h1": vals["h1"]["B3_absS11"], "absS11_h2": vals["h2"]["B3_absS11"],
                                     "exact_absS11": float(abs(s11_b3))}},
            "S_all": {"values": allS}}
