#!/usr/bin/env python3
"""Vertex check of omega-core's field against occt's B-rep, on a few cases.

    python3 vertextest.py CASE_ID...

Per case: occt's runner writes the STEP (Studio's python, which has OCP); harness/mass measures it and
it counts as the reference only if its volume and area match the case's expected values (the case's
tolerance); omega's tape comes from bench-run gsl; OCC meshes the STEP and the field is evaluated at
every vertex; where OCC's own area or volume of the file it read is off the expected values by more than 1e-4, the
case has no reference. Fails if any vertex has |f|/|grad f| > max(1e-6 * volume/area, 2 x 2^-24 x the largest coordinate), unless a rigid move carrying some vertex more than
1e-3 of the diagonal puts every vertex within tolerance (then "placement differs"). Writes vertextest.json.
"""
import importlib.util, json, os, subprocess, sys, tempfile, time

ROOT = "/Users/blake/github/brep-bench"
HERE = os.path.dirname(os.path.abspath(__file__))
GSL = "/Users/blake/github/omega-core-wt-benchrun/bin/gsl"
PY = "/Applications/Studio.app/Contents/Resources/studio/python/bin/python3"
MASS = f"{ROOT}/harness/mass/target/release/mass"   # cargo build --release --manifest-path harness/mass/Cargo.toml
PROBE = f"{ROOT}/harness/field/target/release/examples/pointprobe"   # cargo build --release --example pointprobe (in harness/field)
spec = importlib.util.spec_from_file_location("report", f"{HERE}/report.py")
report = importlib.util.module_from_spec(spec); spec.loader.exec_module(report)

cases = sys.argv[1:]
paths = dict(report.implementations([]))
tmp = tempfile.mkdtemp(prefix="vertex-")
rows = []
for n, cid in enumerate(cases, 1):
    row = {"case": cid}
    line = f"[{n}/{len(cases)}] {cid}: "
    exp = report.expected(cid)
    stem = cid.replace("/", "__")
    step, tape = f"{tmp}/{stem}.step", f"{tmp}/{stem}.tape"
    t0 = time.time()
    try:
        p = subprocess.run([PY, f"{ROOT}/kernels/occt/run.py", cid, f"{tmp}/{stem}.stl", step],
                           capture_output=True, text=True, timeout=300, cwd=ROOT)
    except subprocess.TimeoutExpired:
        p = None
    row["occt_seconds"] = time.time() - t0
    if not os.path.exists(step):
        row["result"] = "no occt STEP: " + ((p.stdout + p.stderr).strip()[-150:] if p else "timeout")
        print(line + row["result"], flush=True); rows.append(row); continue
    try:
        m = json.loads(subprocess.run([MASS, step], capture_output=True, text=True, timeout=300).stdout)
        assert "volume" in m and "area" in m
    except Exception as e:
        row["result"] = f"harness/mass failed on occt's STEP: {e!r}"[:200]
        print(line + row["result"], flush=True); rows.append(row); continue
    row["occt"] = {"volume": m["volume"], "area": m["area"]}
    if not exp:
        row["result"] = "no expected values"
        print(line + row["result"], flush=True); rows.append(row); continue
    ve, ae = abs(m["volume"] / exp["volume"] - 1), abs(m["area"] / exp["area"] - 1)
    row["occt_error"] = [ve, ae]
    if ve > exp["tolerance"] or ae > exp["tolerance"]:
        row["result"] = f"occt STEP is not a reference (vol {ve:.1e} area {ae:.1e})"
        print(line + row["result"], flush=True); rows.append(row); continue
    if subprocess.run([GSL, "compile", "-t", "tape", "--no-meta", "-o", tape, paths[cid]],
                      capture_output=True).returncode:
        row["result"] = "no tape"
        print(line + row["result"], flush=True); rows.append(row); continue
    tol = 1e-6 * exp["volume"] / exp["area"]
    t1 = time.time()
    try:
        q = subprocess.run([PY, f"{HERE}/vertexcheck.py", step, tape, repr(tol), PROBE, GSL, paths[cid]],
                           capture_output=True, text=True, timeout=600)
        v = json.loads(q.stdout)
    except Exception as e:
        row["result"] = f"vertex check failed to run: {e!r} {(q.stderr if 'q' in dir() else '')[-150:]}"[:300]
        print(line + row["result"], flush=True); rows.append(row); continue
    tol = v.get("tol_used", tol)
    row.update(tol=tol, check_seconds=time.time() - t1, step=step, tape=tape, **v)
    # OCC's own integration of curved faces is good to about 1e-5; a misread is off by far more (1.7e-4 and up seen)
    rve, rae = abs(v["read_volume"] / exp["volume"] - 1), abs(v["read_area"] / exp["area"] - 1)
    if rve > 1e-4 or rae > 1e-4:
        row["result"] = f"no reference: OCC misreads occt's STEP (vol {rve:.1e} area {rae:.1e})"
        print(line + row["result"], flush=True); rows.append(row); continue
    pl = v.get("placement")
    if v["over"] and pl and pl["passes"] and pl["largest_move"] > 1e-3 * pl["diag"]:
        row["result"] = (f"placement differs: passes after a turn of {pl['turn_degrees']:.4g} deg and a shift of "
                         f"{[round(x, 6) for x in pl['shift']]}")
        print(line + row["result"], flush=True); rows.append(row)
        json.dump(rows, open(os.path.join(HERE, "vertextest.json"), "w"), indent=1); continue
    row["result"] = "pass" if v["over"] == 0 else "FAIL"
    print(line + f"{row['result']}  {v['vertices']} vertices, worst {v['worst']:.2e} (tol {tol:.1e}), "
          f"{v['over']} over; occt {row['occt_seconds']:.1f} s, check {row['check_seconds']:.1f} s", flush=True)
    rows.append(row)
    json.dump(rows, open(os.path.join(HERE, "vertextest.json"), "w"), indent=1)
json.dump(rows, open(os.path.join(HERE, "vertextest.json"), "w"), indent=1)
