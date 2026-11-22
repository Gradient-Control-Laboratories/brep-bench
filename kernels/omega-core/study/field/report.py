#!/usr/bin/env python3
"""A side report, not a grade: omega-core's cases measured from their fields, beside the mesh.

    python3 kernels/omega-core/study/field/report.py --gsl PATH/TO/gsl [--threads 2] [--rtol 1e-7]
                                                     [--timeout 600] [--case PREFIX]...

For each implementation in kernels/omega-core/cases/ that has code (a file that only refuses is
left out), it writes the field with `gsl compile -t tape`, timed, and has the harness's field
measurer (harness/field/, built first where it is not) measure the tape's solid, untimed. It sets
the measures beside the case's expected volume and area and beside omega-core's graded result in
results/omega-core.json (its mesh, measured to 1e-3), and writes them all to report.json beside
this file, with a summary on standard output.

A field passes here when its volume and area are within 1e-6 of the expected values (a case's own
`tolerance` replaces it) and the field is proven bounded. Nothing here changes a grade, the runner
or the harness's run; the runner never reads this folder.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
CASES = os.path.join(ROOT, "kernels", "omega-core", "cases")
FIELD_RS = os.path.join(ROOT, "harness", "field")
FIELD_BIN = os.path.join(FIELD_RS, "target", "release", "field")


def implementations(prefixes):
    """(case id, path) of every implementation with code, in order."""
    out = []
    for category in sorted(os.listdir(CASES)):
        folder = os.path.join(CASES, category)
        if not os.path.isdir(folder):
            continue
        for name in sorted(os.listdir(folder)):
            if not name.endswith(".gsl"):
                continue
            cid = f"{category}/{name[:-4].replace('_', '-')}"
            if prefixes and not any(cid.startswith(p) for p in prefixes):
                continue
            path = os.path.join(folder, name)
            with open(path) as f:
                code = [l for l in f.read().splitlines() if l.strip() and not l.strip().startswith("//")]
            if code:
                out.append((cid, path))
    return out


def expected(cid):
    """The case's expected volume, area and tolerance, or None where it gives none."""
    path = os.path.join(ROOT, "cases", cid + ".md")
    if not os.path.exists(path):
        return None
    header = tomllib.loads(open(path).read().split("+++")[1])
    if "volume" not in header or "area" not in header:
        return None
    return {"volume": header["volume"]["value"], "area": header["area"]["value"],
            "tolerance": header.get("tolerance", 1e-6)}


def mesh_results():
    path = os.path.join(ROOT, "results", "omega-core.json")
    if not os.path.exists(path):
        return {}
    return {c["case"]: c for c in json.load(open(path))["cases"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gsl", required=True, help="the gsl program that writes the tapes")
    ap.add_argument("--threads", default="2")
    ap.add_argument("--rtol", default="1e-7")
    ap.add_argument("--timeout", type=float, default=600.0)
    ap.add_argument("--case", action="append", default=[], help="only case ids starting with this")
    args = ap.parse_args()

    built = subprocess.run(["cargo", "build", "--release", "--manifest-path", os.path.join(FIELD_RS, "Cargo.toml")],
                           capture_output=True, text=True)
    if built.returncode != 0:
        sys.exit("harness/field did not build:\n" + built.stderr[-2000:])
    gsl_version = subprocess.run([args.gsl, "version"], capture_output=True, text=True).stdout.strip()

    meshes = mesh_results()
    rows = []
    tapes = tempfile.mkdtemp(prefix="field-tapes-")
    todo = implementations(args.case)
    for n, (cid, path) in enumerate(todo, 1):
        row = {"case": cid}
        mesh = meshes.get(cid)
        if mesh:
            row["mesh"] = {"outcome": mesh["outcome"], "why": mesh.get("why", ""), "seconds": mesh.get("own_seconds")}
        exp = expected(cid)
        tape = os.path.join(tapes, cid.replace("/", "__") + ".tape")
        t0 = time.monotonic()
        wrote = subprocess.run([args.gsl, "compile", "-t", "tape", "--no-meta", "-o", tape, path],
                               capture_output=True, text=True)
        row["tape_seconds"] = round(time.monotonic() - t0, 3)
        if wrote.returncode != 0:
            row["field"] = {"outcome": "no tape", "why": (wrote.stderr.strip().splitlines() or ["?"])[-1][:300]}
        else:
            try:
                p = subprocess.run([FIELD_BIN, tape, "--rtol", args.rtol], capture_output=True, text=True,
                                   timeout=args.timeout, env=dict(os.environ, FIELD_THREADS=args.threads))
                m = json.loads(p.stdout.strip().splitlines()[-1])
            except subprocess.TimeoutExpired:
                m = {"error": f"not measured in {args.timeout:g} s"}
            except (json.JSONDecodeError, IndexError):
                m = {"error": "no answer: " + (p.stderr.strip().splitlines() or ["?"])[-1][:300]}
            row["field"] = m
            if "volume" in m:
                if exp is None:
                    m["outcome"] = "built" if m["bounded"] else "wrong"
                else:
                    tol = exp["tolerance"]
                    m["volume_error"] = abs(m["volume"] / exp["volume"] - 1)
                    m["area_error"] = abs(m["area"] / exp["area"] - 1)
                    ok = m["volume_error"] <= tol and m["area_error"] <= tol and m["bounded"]
                    m["outcome"] = "pass" if ok else "wrong"
            else:
                m["outcome"] = "invalid" if "invalid" in m else "not measured"
        rows.append(row)
        f = row["field"]
        line = f"[{n}/{len(todo)}] {cid}: field {f['outcome']}"
        if "volume_error" in f:
            line += f" (vol {f['volume_error']:.1e}, area {f['area_error']:.1e}, {f['seconds']:.0f} s)"
        elif f.get("error") or f.get("why"):
            line += f" ({(f.get('error') or f.get('why'))[:100]})"
        if mesh:
            line += f"; mesh {mesh['outcome']}"
        print(line, flush=True)
        with open(os.path.join(HERE, "report.json"), "w") as out:
            json.dump({"gsl": gsl_version, "rtol": float(args.rtol), "threads": int(args.threads), "cases": rows},
                      out, indent=1)

    tally = {}
    for r in rows:
        key = (r["field"]["outcome"], r.get("mesh", {}).get("outcome", "not graded"))
        tally[key] = tally.get(key, 0) + 1
    print("\nfield outcome x mesh outcome:")
    for (fo, mo), k in sorted(tally.items(), key=lambda kv: -kv[1]):
        print(f"  {k:4d}  field {fo:13s} mesh {mo}")


if __name__ == "__main__":
    main()
