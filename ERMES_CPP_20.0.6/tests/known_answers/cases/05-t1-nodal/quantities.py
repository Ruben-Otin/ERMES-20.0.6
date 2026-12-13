"""Case 05-t1-nodal: error of arg S21 of the empty WR-90 guide (box mesher, nodal RME_2nd) against the exact TE10 phase.
Check B is a cap (no independent solver): e2 <= 5.2e-4 rad. |S11| is reported."""
import json


def quantities(case_dir, run_dirs, read):
    ref = json.loads((case_dir / "case.json").read_text())["quantities"][0]["reference"]
    info = {h: read.parse_info(run_dirs[h] / "T1.info") for h in ("h1", "h2")}
    e = {h: abs(float(read.wrap(info[h]["S"]["S21"]["arg_rad"] - ref))) for h in info}
    return {"argS21": {"e1": e["h1"], "e2": e["h2"], "pair": None,
                       "values": {f"argS21_{h}": info[h]["S"]["S21"]["arg_rad"] for h in info}},
            "absS11": {"values": {f"absS11_{h}": info[h]["S"]["S11"]["abs"] for h in info}},
            "S_all": {"values": {h: {s: dict(v) for s, v in info[h]["S"].items()} for h in info}}}
