"""Case 10-exit-status: the judged quantity is the exit status of each run (checked by the runner against expect_status);
the last line of each .info file and the S-parameters of ok-direct are reported (the regression layer's CHANGED)."""


def quantities(case_dir, run_dirs, read):
    last, S = {}, {}
    for rid, d in run_dirs.items():
        last[rid] = read.last_line(d / "T1.info")
    try:
        S = {s: dict(v) for s, v in read.parse_info(run_dirs["ok-direct"] / "T1.info")["S"].items()}
    except FileNotFoundError:
        pass
    return {"last_info_line": {"values": last}, "S_ok_direct": {"values": S}}
