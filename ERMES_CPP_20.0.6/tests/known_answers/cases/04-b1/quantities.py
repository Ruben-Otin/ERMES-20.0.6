"""Case 04-b1: error of arg S21 against the exact TE10 phase, and the pair check against an independent
finite-element solver written for these cases (not included; port with areas: ports.robin.S11_area and S21_area)."""
import json

import numpy as np

MESH = {"h1": 4, "h2": 2}


def _ports(case_dir, h):
    return json.loads((case_dir / "reference" / f"B1_h{MESH[h]}_p2_PEC.json").read_text())["ports"]["robin"]


def _c(d):
    return complex(d["re"], d["im"])


def quantities(case_dir, run_dirs, read):
    case = json.loads((case_dir / "case.json").read_text())
    ref = case["quantities"][0]["reference"]
    e, pair, vals, diff = {}, 0.0, {}, {}
    for h in ("h1", "h2"):
        info = read.parse_info(run_dirs[h] / "WG.info")
        pj = _ports(case_dir, h)
        arg = info["S"]["S21"]["arg_rad"]
        e[h] = abs(float(read.wrap(arg - ref)))
        pair = float(np.max([pair] + [abs(read.s_complex(info, s) - _c(pj[f"{s}_area"])) for s in ("S11", "S21")]))  # np.max keeps a NaN
        diff[h] = max(abs(_c(pj[f"{s}_area"]) - _c(pj[f"{s}_noarea"])) for s in ("S11", "S21"))
        vals[h] = {s: dict(info["S"][s]) for s in ("S11", "S21")}
    return {"argS21": {"e1": e["h1"], "e2": e["h2"], "pair": float(pair),
                       "values": {"argS21_h1": vals["h1"]["S21"]["arg_rad"], "argS21_h2": vals["h2"]["S21"]["arg_rad"]},
                       "note": f"port-sum difference with minus without areas (independent solver): h1 {diff['h1']:.2e}, h2 {diff['h2']:.2e}"},
            "absS11": {"values": {"absS11_h1": vals["h1"]["S11"]["abs"], "absS11_h2": vals["h2"]["S11"]["abs"]}},
            "S_all": {"values": vals}}
