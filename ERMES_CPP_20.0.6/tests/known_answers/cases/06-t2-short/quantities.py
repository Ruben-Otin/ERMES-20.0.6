"""Case 06-t2-short: error of arg S11 of the WR-90 guide shorted at the far end (box mesher, EDG_2nd) against the exact
+0.9114789 rad. Check B is a cap: e2 <= 2.5e-4 rad. |S11| - 1 is reported."""
import json


def quantities(case_dir, run_dirs, read):
    ref = json.loads((case_dir / "case.json").read_text())["quantities"][0]["reference"]
    info = {h: read.parse_info(run_dirs[h] / "T2.info") for h in ("h1", "h2")}
    e = {h: abs(float(read.wrap(info[h]["S"]["S11"]["arg_rad"] - ref))) for h in info}
    return {"argS11": {"e1": e["h1"], "e2": e["h2"], "pair": None,
                       "values": {f"argS11_{h}": info[h]["S"]["S11"]["arg_rad"] for h in info}},
            "absS11_minus_1": {"values": {f"absS11_minus_1_{h}": info[h]["S"]["S11"]["abs"] - 1.0 for h in info}},
            "S_all": {"values": {h: {s: dict(v) for s, v in info[h]["S"].items()} for h in info}}}
