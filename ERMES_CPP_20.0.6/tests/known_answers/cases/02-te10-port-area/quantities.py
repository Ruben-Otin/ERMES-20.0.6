"""Case 02-te10-port-area: relative error of alpha = -ln(|S21| lossy / |S21| lossless) / L (L = 0.1 m) against the alpha of
the guide with its ends, on B2G (a mesh whose edge length falls from h in the middle to h/2 at the narrow walls, so that the
port triangles have unequal areas). Pair: the independent solver's port with areas (ports.robin.S11_area, S21_area), all 4 runs."""
import json

import numpy as np

MESH = {"h1": 4, "h2": 3}
L = 0.1


def _c(d):
    return complex(d["re"], d["im"])


def quantities(case_dir, run_dirs, read):
    case = json.loads((case_dir / "case.json").read_text())
    ref = case["quantities"][0]["reference"]
    e, pair, vals, diff, allS = {}, 0.0, {}, {}, {}
    for h in ("h1", "h2"):
        info = {v: read.parse_info(run_dirs[f"{h}-{v}"] / "WG.info") for v in ("lossless", "lossy")}
        a = -np.log(info["lossy"]["S"]["S21"]["abs"] / info["lossless"]["S"]["S21"]["abs"]) / L
        e[h], vals[h] = abs(float(a) - ref) / ref, float(a)
        for v, tag in (("lossless", "PEC"), ("lossy", "IBC")):
            pj = json.loads((case_dir / "reference" / f"B2G_h{MESH[h]}_p2_{tag}.json").read_text())["ports"]["robin"]
            pair = float(np.max([pair] + [abs(read.s_complex(info[v], s) - _c(pj[f"{s}_area"])) for s in ("S11", "S21")]))  # np.max keeps a NaN
            diff[h, v] = max(abs(_c(pj[f"{s}_area"]) - _c(pj[f"{s}_noarea"])) for s in ("S11", "S21"))
            allS[f"{h}-{v}"] = {s: dict(info[v]["S"][s]) for s in ("S11", "S21")}
    dtxt = ", ".join(f"{h} {v}: {diff[h, v]:.1e}" for h in ("h1", "h2") for v in ("lossless", "lossy"))
    return {"alpha": {"e1": e["h1"], "e2": e["h2"], "pair": float(pair), "values": {"alpha_h1": vals["h1"], "alpha_h2": vals["h2"]},
                      "note": f"port-sum difference with minus without areas (independent solver) {dtxt}"},
            "S_all": {"values": allS}}
