"""Runner of the ERMES known-answer test suite.

python run_suite.py --ermes <exe> [--cases <dir>] [--only <names>] [--keep] [--out <dir>] [--store-release]

Python 3 and numpy only. Each case runs in a fresh folder (a temporary one, or <out>/<case> with --out; --keep keeps it),
each ERMES run at most 120 s, one thread (OMP_NUM_THREADS=1). Prints one line per judged quantity and one per case
(PASS, FAIL, XFAIL or XPASS; CHANGED or not; time; peak memory), writes results.json (in --out, else the current
folder) and exits 1 if any case FAILs, 2 if --only or --out is refused.

--only: comma-separated case names, or prefixes of them ("04", "04-b1").
--store-release: (on the release executable only) write each case's reference/release/ (the .info and Integrals
  files of each run), reference/release_values.json (the quantities' values, the baseline of CHANGED) and the case.json
  keys "measured" and "release_outputs_sha256".

Conventions fixed here (the cases follow them):
- quantities.py: quantities(case_dir, run_dirs, read), as README.md says. A judged quantity returns "e1", "e2",
  "pair" (None for cap cases) and "values"; a reported one returns {"values": {...}} only. "note" (a string) is printed.
- make_inputs.py (cases with a generated input): `python make_inputs.py <workdir>` writes the generated files into
  <workdir> at the paths named in case.json "generated_inputs"; the runner then checks each:
  length equal, Frobenius norm to 1e-10 relative, and the complex sum of the file's numbers, read as consecutive
  (re, im) pairs, to max(1e-10 |stored sum|, 100 eps sqrt(length) fro), the second a bound on a change of summation
  order (the wedges' imaginary sums nearly cancel, so the parts are not judged each relative to itself). A make_inputs.py that exits with a non-zero status fails the case ("generated input failed"). A make_inputs.py that defines describe(path) -> {"length", "fro", "sum": [re, im]} replaces that reading.
- CHANGED has two parts. (1) Values: any number in a quantity's "values" differing from reference/release_values.json
  by more than tol * max(1, |stored|), tol = 2e-6 (strings must be equal): one tolerance for every quantity, at or
  below every quantity's eps_floor when |stored| <= 1, so it may report a change below a floor (a regression notice,
  never a verdict). (2) Fields: a quantity may return "fields": {label:
  array} (the field cases 1a-1c, 11, 12 return ERMES's E at the printed points of each mesh); each is compared with
  reference/release_fields.npz by relative L2 over all its values and flagged above the quantity's eps_floor.
- --store-release stores a case only when its verdict is the expected one (PASS, or XFAIL for an expected failure),
  unless --override-reason is given.
"""
import argparse
import datetime
import importlib.util
import json
import math
import os
import pathlib
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ermes_read as read  # noqa: E402

RELEASE = {"version": "20.0.6", "commit": "e4655cd2", "exe": "ERMES_20.0.6.exe", "sha256_prefix": "8e082d9f"}
TIMEOUT = 120
CHANGED_TOL = 2e-6
GATE_TOL = 1e-10


# ---------------------------------------------------------------------------------------------------------------
def write_lf(path, text):
    """Write text with LF line ends on every system (Path.write_text takes newline= only from Python 3.10)."""
    with open(path, "w", newline="\n") as f:
        f.write(text)


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def peak_memory_gb(proc):
    """Peak working set of a finished child, in GB, from its process handle (Windows: GetProcessMemoryInfo);
    elsewhere the largest resident set of any finished child (an upper bound). None if it cannot be read."""
    try:
        if os.name == "nt":
            import ctypes
            from ctypes import wintypes

            class PMC(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + \
                           [(n, ctypes.c_size_t) for n in ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                                                           "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
                                                           "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]
            pmc = PMC()
            pmc.cb = ctypes.sizeof(PMC)
            f = ctypes.windll.psapi.GetProcessMemoryInfo
            f.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
            if f(wintypes.HANDLE(int(proc._handle)), ctypes.byref(pmc), pmc.cb):
                return pmc.PeakWorkingSetSize / 2**30
            return None
        import resource
        r = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        return r * (1 if sys.platform == "darwin" else 1024) / 2**30
    except Exception:
        return None


def run_ermes(exe, folder, problem):
    """Run `exe problem` in folder. Returns {"status", "time_s", "peak_mem_gb", "info_peak_mem_gb", "timeout"}."""
    for sub in ("Fields", "Integrals"):
        (folder / sub).mkdir(exist_ok=True)
    # ERMES reads these three from the environment; a value left in the shell would change the solver under test
    env = {k: v for k, v in os.environ.items() if k.upper() not in ("ERMES_SOLVER", "ERMES_BLAS", "ERMES_ORDERING")}
    env["OMP_NUM_THREADS"] = "1"
    out = {"status": None, "timeout": False, "peak_mem_gb": None}

    def go():
        t0 = time.time()
        with open(folder / f"{problem}.info", "w") as fo, open(folder / f"{problem}.err", "w") as fe:
            p = subprocess.Popen([str(exe), problem], cwd=folder, stdout=fo, stderr=fe, env=env)
            try:
                out["status"] = p.wait(timeout=TIMEOUT)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()
                out["timeout"] = True
            out["peak_mem_gb"] = peak_memory_gb(p)
        out["time_s"] = time.time() - t0

    go()
    try:
        out["info_peak_mem_gb"] = read.parse_info(folder / f"{problem}.info")["peak_mem_gb"]
    except Exception:
        out["info_peak_mem_gb"] = None
    return out


# ---------------------------------------------------------------------------------------------------------------
def numbers_of(path):
    v = np.array(re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", pathlib.Path(path).read_text(errors="replace")), float)
    return v[: len(v) // 2 * 2].reshape(-1, 2) @ np.array([1, 1j])


def describe(path, mod=None):
    if mod is not None and hasattr(mod, "describe"):
        return mod.describe(path)
    return stats(numbers_of(path))


def stats(z):
    """The gate's statistics of a complex array: length, Frobenius norm, plain sum and weighted sum
    sum_k w_k z_k with w_k = (k + 1/2)/n. The weighted sum sees what the plain sum cannot when one part's sum cancels
    (the wedges' imaginary parts carry most of the norm but sum to ~1e-12, so conj(z) would pass the others). The
    cases' own describe() functions compute the same four numbers."""
    z = np.asarray(z, dtype=np.complex128)
    w = (np.arange(z.size, dtype=float) + 0.5) / max(z.size, 1)
    s, ws = z.sum(), (w * z).sum()
    return {"length": int(z.size), "fro": float(np.linalg.norm(z)), "sum": [float(s.real), float(s.imag)],
            "wsum": [float(ws.real), float(ws.imag)]}


def gate(case, workdir, mod):
    """The generated-input gate. Returns a list of messages (empty if all is as stored)."""
    bad = []
    for rel, stored in case.get("generated_inputs", {}).items():
        f = workdir / rel
        if not f.exists():
            bad.append(f"generated input differs: {rel} not written")
            continue
        d = describe(f, mod)
        # The sum's parts can nearly cancel (the wedges' imaginary sums are ~1e-12 beside real sums of ~1e4), so each
        # part is not judged relative to itself. Each complex sum (plain and weighted,
        # |w_k| <= 1) is judged: |change| at most 1e-10 |stored sum|, or 100 eps sqrt(n) fro if larger. The second term
        # is a margin for a change of summation order: rounding moves a sum of n terms by about eps sum|z_i| (log2 n
        # times that at worst for numpy's pairwise sum, n times for a sequential one), and eps sum|z_i| <= eps sqrt(n)
        # fro (Cauchy-Schwarz); measured on case 11 h1, a reversed sequential sum moved by 4.7e-9 against 7.1e-6.
        if "wsum" not in stored:
            bad.append(f"generated input differs: {rel} has no stored weighted sum (wsum) in case.json")
            continue
        tiny = 100 * np.finfo(float).eps * math.sqrt(stored["length"]) * abs(stored["fro"])
        def near(key):
            return math.hypot(d[key][0] - stored[key][0], d[key][1] - stored[key][1]) <= \
                max(GATE_TOL * math.hypot(*stored[key]), tiny)
        ok = d["length"] == stored["length"] and \
            abs(d["fro"] - stored["fro"]) <= GATE_TOL * abs(stored["fro"]) and near("sum") and near("wsum")
        if not ok:
            bad.append(f"generated input differs: {rel} (length {d['length']} vs {stored['length']}, fro {d['fro']:.12g} vs "
                       f"{stored['fro']:.12g}; sha256 {read.sha256(f)[:16]})")
    return bad


# ---------------------------------------------------------------------------------------------------------------
def flatten(x, prefix=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from flatten(v, f"{prefix}{k}.")
    elif isinstance(x, (list, tuple, np.ndarray)) and not isinstance(x, str):
        for i, v in enumerate(np.asarray(x, dtype=object).ravel() if isinstance(x, np.ndarray) else x):
            yield from flatten(v, f"{prefix}{i}.")
    else:
        yield prefix[:-1], x


def changed_against(case_dir, qres):
    """List of (quantity, key, stored, now) differing from reference/release_values.json; None if nothing is stored."""
    f = case_dir / "reference" / "release_values.json"
    if not f.exists():
        return None
    stored = json.loads(f.read_text())["values"]
    out = []
    for q, sv in stored.items():
        nv = dict(flatten(qres.get(q, {}).get("values", {})))
        for k, s in flatten(sv):
            n = nv.get(k)
            if isinstance(s, str) or n is None or isinstance(n, str):
                if n != s:
                    out.append((q, k, s, n))
            elif not abs(float(n) - float(s)) <= CHANGED_TOL * max(1.0, abs(float(s))):
                out.append((q, k, s, n))
    return out


ORDER_NOT_JUDGED = -1e8  # p_min at or below this: the order is reported, not judged (case 7)


def fields_changed_against(case_dir, case, fields):
    """Field-level CHANGED: each field a quantity returned under "fields" against
    reference/release_fields.npz, by relative L2 over all its printed values, flagged above the quantity's eps_floor.
    Returns (items, note): items as changed_against's; note says when no field is stored."""
    fields = fields or {}
    f = case_dir / "reference" / "release_fields.npz"
    if not f.exists():
        return [], ("fields not stored" if fields else None)
    z = np.load(f)
    eps = {q["name"]: q.get("eps_floor", 2e-6) for q in case["quantities"]}
    out = []
    for key, arr in fields.items():
        q = key.split("__")[0]
        if key not in z.files:
            out.append((q, key, "not stored", "present"))
            continue
        s = z[key]
        if s.shape != arr.shape:
            out.append((q, key, f"shape {s.shape}", f"shape {arr.shape}"))
            continue
        d = float(np.linalg.norm(arr - s) / max(np.linalg.norm(s), 1e-300))
        if not d <= eps.get(q, 2e-6):
            out.append((q, key, "release field", f"relative L2 {d:.2e} > {eps.get(q, 2e-6):.0e}"))
    for key in z.files:  # a stored field no longer returned
        if key not in fields:
            out.append((key.split("__")[0], key, "stored", "not returned"))
    return out, None


def judge(q, res, r):
    """The pass rule (checks A and B, README.md) for one judged quantity. Returns a dict with p_obs, floor, A, B, valid, passed, text.
    valid is False when a check could not be evaluated (errors, r or the pair missing or not finite): such a quantity
    fails, and an expected-failure case with one is FAIL, not XFAIL (XFAIL needs a pair evaluated and found above
    delta)."""
    e1, e2, pair = res.get("e1"), res.get("e2"), res.get("pair")
    d = {"e1": e1, "e2": e2, "pair": pair, "r": r, "valid": False}
    floor_e = 10 * (q.get("eps_floor", 0) + q.get("eps_ref", 0))
    if e1 is None or e2 is None or not read.finite([e1, e2]):
        return {**d, "A": False, "B": False, "passed": False, "text": "INVALID: no errors (NaN or missing)"}
    if not r or not read.finite(r):
        return {**d, "A": False, "B": False, "passed": False, "text": "INVALID: mesh ratio r not available (tetrahedra not counted)"}
    if r <= 1:
        return {**d, "A": False, "B": False, "passed": False, "text": f"INVALID: mesh ratio r = {r:.3f} <= 1 (meshes not refined)"}
    cb = q["check_b"]
    if cb["kind"] == "pair" and (pair is None or not read.finite(pair)):
        return {**d, "A": False, "B": False, "passed": False,
                "text": f"e1 {e1:.3e}  e2 {e2:.3e}  INVALID: pair {'missing' if pair is None else pair} (not evaluated)"}
    d["valid"] = True
    d["p_obs"] = math.log(e1 / e2) / math.log(r) if e1 > 0 and e2 > 0 and r > 1 else None
    d["at_floor"] = e2 < floor_e
    order_judged = q["p_min"] > ORDER_NOT_JUDGED
    if order_judged and not d["at_floor"] and d["p_obs"] is None:  # e1 = 0 above the floor: no order
        return {**d, "valid": False, "A": False, "B": False, "passed": False,
                "text": f"e1 {e1:.3e}  e2 {e2:.3e}  r {r:.3f}  INVALID: order undefined (e1 = 0 above the floor)"}
    if not order_judged:
        d["A"] = True
    else:
        d["A"] = True if d["at_floor"] else (d["p_obs"] is not None and d["p_obs"] >= q["p_min"])
    if cb["kind"] == "pair":
        d["B"] = pair <= cb["delta"]
        btxt = f"B pair {pair:.2e} {'<=' if d['B'] else '>'} {cb['delta']:.0e}"
    else:
        d["B"] = e2 <= cb["e_cap"]
        btxt = f"B e2/cap {e2 / cb['e_cap']:.2f} (cap {cb['e_cap']:.3g})"
    d["passed"] = bool(d["A"] and d["B"])
    ptxt = f"{d['p_obs']:.2f}" if d["p_obs"] is not None else "undefined"
    if not order_judged:
        atxt = f"A p_obs {ptxt} (reported, not judged)"
    elif d["at_floor"]:
        atxt = "A at the floor"
    else:
        atxt = f"A p_obs {ptxt} (p_min {q['p_min']})"
    d["text"] = (f"e1 {e1:.3e}  e2 {e2:.3e}  r {r:.3f}  {atxt} {'ok' if d['A'] else 'FAIL'}  |  {btxt} "
                 f"{'ok' if d['B'] else 'FAIL'}" + (f"  [{res['note']}]" if res.get("note") else ""))
    return d


def run_case(exe, case_dir, base, keep):
    case = json.loads((case_dir / "case.json").read_text())
    name = case["name"]
    workdir = (base / name) if base else pathlib.Path(tempfile.mkdtemp(prefix=f"ermes-suite-{name}-"))
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    rec = {"name": name, "workdir": str(workdir), "runs": {}, "quantities": {}, "messages": []}
    mod, gen_msgs = None, []
    if (case_dir / "make_inputs.py").exists():
        try:
            mod = load_module(case_dir / "make_inputs.py", "make_inputs_" + name.replace("-", "_"))
        except Exception as e:  # fail the case, not the runner
            gen_msgs.append(f"generated input failed: make_inputs.py not importable: {type(e).__name__}: {e}")
    runs = case["runs"]
    for run in runs:
        src = case_dir / run["dir"]
        if src.exists():
            shutil.copytree(src, workdir / run["dir"])
        else:
            (workdir / run["dir"]).mkdir(parents=True)
    if mod is not None:
        g = subprocess.run([sys.executable, str(case_dir / "make_inputs.py"), str(workdir)], check=False)
        if g.returncode != 0:
            gen_msgs.append(f"generated input failed: make_inputs.py exit status {g.returncode}")
    gate_msgs = gen_msgs if gen_msgs else gate(case, workdir, mod)
    rec["messages"] += gate_msgs
    run_dirs, ok_runs = {}, not gate_msgs
    for run in runs:
        f = workdir / run["dir"]
        run_dirs[run["id"]] = f
        if gate_msgs:
            continue
        r = run_ermes(exe, f, run["problem"])
        want = run.get("expect_status", 0)
        r["expected_status"] = want
        r["tets"] = read.count_tets(f, run["problem"])
        rec["runs"][run["id"]] = r
        if r["timeout"]:
            ok_runs = False
            rec["messages"].append(f"run {run['id']}: timeout (> {TIMEOUT} s)")
        elif r["status"] != want:
            ok_runs = False
            rec["messages"].append(f"run {run['id']}: exit status {r['status']}, expected {want}")
    # mesh ratio
    mesh = case.get("mesh") or {}
    stored_tets = mesh.get("tets") or {}
    N = {}
    for run in runs:
        if run["id"] not in rec["runs"]:
            continue
        t = rec["runs"][run["id"]].get("tets")
        if run.get("mesh") and t is None:
            ok_runs = False
            rec["messages"].append(f"run {run['id']}: tetrahedra not counted (mesh {run['mesh']})")
        if run.get("mesh") and t is not None:
            if stored_tets.get(run["mesh"]) in (None, 0):
                ok_runs = False
                rec["messages"].append(f"run {run['id']}: case.json records no tetrahedron count for mesh {run['mesh']}")
            elif stored_tets[run["mesh"]] != t:
                ok_runs = False
                rec["messages"].append(f"run {run['id']}: {t} tetrahedra, but case.json records {stored_tets[run['mesh']]} "
                                       f"for mesh {run['mesh']}")
            if run["mesh"] not in N:
                N[run["mesh"]] = t
            elif N[run["mesh"]] != t:
                ok_runs = False
                rec["messages"].append(f"run {run['id']}: {t} tetrahedra, but {N[run['mesh']]} in an earlier run of mesh {run['mesh']}")
    def ratio(ids):
        return (N[ids[1]] / N[ids[0]]) ** (1 / mesh["D"]) if mesh.get("D") and all(i in N for i in ids) else None
    r_ratio = ratio(["h1", "h2"])
    if r_ratio:
        rec.update(N1=N["h1"], N2=N["h2"], D=mesh["D"], r=r_ratio)
        if mesh.get("N1") and (mesh["N1"] != N["h1"] or mesh["N2"] != N["h2"]):
            ok_runs = False
            rec["messages"].append(f"tetrahedra {N['h1']}, {N['h2']} differ from case.json ({mesh['N1']}, {mesh['N2']})")
    rec["tets"] = N
    # outputs
    qres, parsed = {}, True
    if rec["runs"] and not gate_msgs and all(not v["timeout"] for v in rec["runs"].values()):
        try:
            qmod = load_module(case_dir / "quantities.py", "quantities_" + name.replace("-", "_"))
            qres = qmod.quantities(case_dir, run_dirs, read)
            rec["_fields"] = {f"{q}__{lab}": np.asarray(a) for q, v in qres.items() for lab, a in v.pop("fields", {}).items()}
            if not read.finite({k: v.get("values", {}) for k, v in qres.items()}):
                parsed = False
                rec["messages"].append("NaN in a value")
        except Exception as e:  # missing or unparsable output
            parsed = False
            rec["messages"].append(f"output not read: {type(e).__name__}: {e}")
    else:
        parsed = False
    # judging
    judged_ok, b_fail, a_fail, invalid = True, False, False, False
    lines = []
    for q in case["quantities"]:
        res = qres.get(q["name"])
        if res is None:
            if q.get("judged"):
                judged_ok = False
                invalid = True
                lines.append(f"  {name}/{q['name']}: INVALID: no result")
            continue
        rec["quantities"][q["name"]] = {"values": res.get("values", {})}
        if q.get("judged"):
            j = judge(q, res, ratio(q["meshes"]) if "meshes" in q else r_ratio)
            rec["quantities"][q["name"]].update({k: v for k, v in j.items() if k != "text"})
            judged_ok &= j["passed"]
            invalid |= not j["valid"]
            b_fail |= j["valid"] and not j["B"]
            a_fail |= j["valid"] and not j["A"]
            lines.append(f"  {name}/{q['name']}: {j['text']}")
        elif res.get("note"):
            lines.append(f"  {name}/{q['name']} (reported): {res['note']}")
    ch = changed_against(case_dir, qres) if parsed and qres else None
    if ch is not None:
        fch, rec["fields_note"] = fields_changed_against(case_dir, case, rec.get("_fields"))
        ch += fch
    rec["changed"] = None if ch is None else bool(ch)
    rec["parsed"] = parsed
    rec["changed_items"] = [] if not ch else [[q, k, s, n] for q, k, s, n in ch[:20]]
    # verdict
    passes = ok_runs and parsed and judged_ok
    expect = case.get("expect", "pass")
    if expect == "fail":  # the short form: any check may fail it
        expect = {"by": None}
    elif expect != "pass" and not (isinstance(expect, dict) and expect.get("by") in (None, "A", "B")):
        rec["messages"].append(f"case.json expect {expect!r} not understood (\"pass\", \"fail\" or {{\"by\": ...}}): FAIL")
        expect, ok_runs, passes = "pass", False, False
    if expect == "pass":
        verdict = "PASS" if passes else "FAIL"
    else:
        if not (ok_runs and parsed):
            verdict = "FAIL"
        elif invalid:
            verdict = "FAIL"
            rec["messages"].append("expected to fail, but a comparison could not be evaluated (missing or NaN): FAIL")
        elif passes:
            verdict = "XPASS"
        elif expect.get("by") == "B" and not b_fail:
            verdict = "FAIL"
            rec["messages"].append("expected to fail by check B, failed by check A only")
        elif expect.get("by") == "A" and not a_fail:
            verdict = "FAIL"
            rec["messages"].append("expected to fail by check A, failed by check B only")
        else:
            verdict = "XFAIL"
    rec["verdict"] = verdict
    rec["time_s"] = sum(v["time_s"] for v in rec["runs"].values())
    pk = [v["peak_mem_gb"] for v in rec["runs"].values() if v["peak_mem_gb"] is not None]
    rec["peak_mem_gb"] = max(pk) if pk else None
    rec["lines"] = lines
    if not keep and not base:
        shutil.rmtree(workdir, ignore_errors=True)
    return rec, case


def store_release(case_dir, case, rec, exe_sha, exe_name, reason=None, fields=None):
    ref = case_dir / "reference"
    rel = ref / "release"
    if rel.exists():
        shutil.rmtree(rel)
    shas = {}
    work = pathlib.Path(rec["workdir"])
    for run in case["runs"]:
        src, dst = work / run["dir"], rel / run["dir"]
        dst.mkdir(parents=True, exist_ok=True)
        for f in [src / f"{run['problem']}.info", *sorted((src / "Integrals").glob("*.dat"))]:
            if f.exists():
                g = dst / f.name
                shutil.copy2(f, g)
                shas[g.relative_to(rel).as_posix()] = read.sha256(g)
    if fields:
        np.savez_compressed(ref / "release_fields.npz", **fields)
    elif (ref / "release_fields.npz").exists():  # no stale field baseline
        (ref / "release_fields.npz").unlink()
    vals = {q: v["values"] for q, v in rec["quantities"].items()}
    write_lf(ref / "release_values.json", json.dumps(
        {"exe": exe_name, "exe_sha256": exe_sha, "date": datetime.date.today().isoformat(), "values": vals}, indent=1,
        default=float) + "\n")
    case["measured"] = {"exe_sha256": exe_sha, "time_s": round(rec["time_s"], 2),
                        "peak_mem_gb": None if rec["peak_mem_gb"] is None else round(rec["peak_mem_gb"], 3),
                        "peak_mem_note": "peak working set of the ERMES process, measured by run_suite.py"
                                         if rec["peak_mem_gb"] is not None else "not measured",
                        "date": datetime.date.today().isoformat()}
    case["release_outputs_sha256"] = shas
    if reason:
        case["release_rewrite_reason"] = {"date": datetime.date.today().isoformat(), "exe_sha256": exe_sha, "reason": reason}
    case.setdefault("mesh", {})["tets"] = rec.get("tets")
    if rec.get("N1"):
        case.setdefault("mesh", {}).update(N1=rec["N1"], N2=rec["N2"], r=round(rec["r"], 4))
    write_lf(case_dir / "case.json", json.dumps(case, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ermes", required=True)
    ap.add_argument("--cases", default=str(HERE / "cases"))
    ap.add_argument("--only", default="")
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--store-release", action="store_true")
    ap.add_argument("--override-reason", default=None,
                    help="with --store-release on an executable that is not the release: why the stored outputs are rewritten "
                         "(written into case.json as release_rewrite_reason)")
    a = ap.parse_args()
    exe = pathlib.Path(a.ermes).resolve()
    sha = read.sha256(exe)
    out = pathlib.Path(a.out).resolve() if a.out else None
    if out:
        out.mkdir(parents=True, exist_ok=True)
    same = sha.startswith(RELEASE["sha256_prefix"])
    if a.store_release and not same and not a.override_reason:
        sys.exit("--store-release refused: the executable is not the release (sha256 prefix "
                 f"{RELEASE['sha256_prefix']}). The stored outputs are rewritten only by the change that "
                 "alters them on purpose: give --override-reason \"...\" to do it, and the reason goes into case.json.")
    print(f"executable {exe}\n  sha256 {sha}\n  release {RELEASE['version']} (commit {RELEASE['commit']}): sha256 prefix "
          f"{RELEASE['sha256_prefix']} -> " + ("the same file" if same else
          "DIFFERENT: CHANGED is read against the release's stored outputs"))
    cases = sorted(d for d in pathlib.Path(a.cases).iterdir() if (d / "case.json").exists())
    if a.only:
        toks = [t.strip() for t in a.only.split(",") if t.strip()]
        unknown = [t for t in toks if not any(d.name.startswith(t) for d in cases)]
        if unknown:
            print("--only: no case starts with " + ", ".join(unknown), file=sys.stderr)
            sys.exit(2)
        cases = [d for d in cases if any(d.name == t or d.name.startswith(t) for t in toks)]
    if not cases:
        print(f"no cases found in {a.cases}", file=sys.stderr)
        sys.exit(2)
    if out and any((out / d.name).resolve() == d.resolve() for d in cases):  # the work folders are emptied first
        print("--out must not be the folder of cases", file=sys.stderr)
        sys.exit(2)
    results, n_fail = {}, 0
    for d in cases:
        rec, case = run_case(exe, d, out, a.keep or bool(out) or a.store_release)  # keep the work folder for --store-release
        fields = rec.pop("_fields", {})
        for ln in rec["lines"]:
            print(ln)
        for m in rec["messages"]:
            print(f"  {rec['name']}: {m}")
        none_txt = "not compared (outputs not read or NaN)" if not rec["parsed"] else "CHANGED: no stored outputs"
        ch = {None: none_txt, True: "CHANGED", False: "not changed"}[rec["changed"]]
        if rec.get("fields_note"):
            ch += f" ({rec['fields_note']})"
        pk = "not measured" if rec["peak_mem_gb"] is None else f"{rec['peak_mem_gb']:.2f} GB"
        print(f"{rec['name']}: {rec['verdict']}  {ch}  time {rec['time_s']:.1f} s  peak memory {pk}")
        if rec["changed"]:
            for q, k, s, n in rec["changed_items"][:6]:
                print(f"    changed {q}.{k}: stored {s} now {n}")
        n_fail += rec["verdict"] == "FAIL"
        results[rec["name"]] = rec
        if a.store_release:
            want = "PASS" if case.get("expect", "pass") == "pass" else "XFAIL"
            if rec["verdict"] != want and not a.override_reason:
                print(f"  {rec['name']}: --store-release skipped: verdict {rec['verdict']}, not {want}; the stored outputs "
                      "are kept (give --override-reason to store them anyway)")
            else:
                store_release(d, case, rec, sha, exe.name, None if (same and rec["verdict"] == want) else a.override_reason,
                              fields)
        if not a.keep and not out:
            pass
    xp = [n for n, r in results.items() if r["verdict"] == "XPASS"]
    if xp:
        print("XPASS (an expected failure passed; does not fail the suite): " + ", ".join(xp))
    summary = {v: sum(r["verdict"] == v for r in results.values()) for v in ("PASS", "FAIL", "XFAIL", "XPASS")}
    print("suite: " + ", ".join(f"{n} {v}" for v, n in summary.items()) +
          f"; total time {sum(r['time_s'] for r in results.values()):.1f} s")
    meta = {"exe": str(exe), "exe_sha256": sha, "same_as_release": same, "python": platform.python_version(),
            "numpy": np.__version__, "date": datetime.datetime.now().isoformat(timespec="seconds"), "summary": summary}
    write_lf((out or pathlib.Path.cwd()) / "results.json",
             json.dumps({"meta": meta, "cases": results}, indent=1, default=float) + "\n")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
