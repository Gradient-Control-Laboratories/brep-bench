#!/usr/bin/env python3
"""The brep-bench runner for omega-core, through its `omega-core` wheel (the `gsl` program), built from
omega-core's source by build.py beside this file.

    python3 kernels/omega-core/run.py CASE OUT.stl     # CASE is an id, e.g. boolean/napkin-ring
    python3 kernels/omega-core/run.py --version

omega-core models a solid as an implicit (signed-distance) field, written in GSL, and meshes it. It
has no boundary representation, so it has no STEP to write and no exact measures of its own: the
runner answers `"measured": "mesh"` and the harness measures the triangles (SPEC.md, "A runner").

The runner finds the case's implementation, `cases/<category>/<name_snake>.gsl` beside this file,
and has `gsl compile` mesh it to OUT.stl, at the compiler's own settings: dual contouring, to its
default depth, over the box the field fills. It sets none of them. It never reads the case's
description: the implementation is the whole of the case here.

A case omega-core cannot express is a file of comments only, saying why: the runner answers the
paragraph that begins `Refused:` as the refusal, in its own words. A source that `gsl compile`
rejects is a fault of the implementation, not a refusal: the runner prints what the compiler said
and exits non-zero, so the harness records a crash. Needs `omega-core`.

`gsl compile` runs in a process group of its own, watched by a small process that kills the group
should the runner end before it: the harness ends a case over its time limit by killing the runner
alone, and `gsl` and the `compile` it starts would otherwise run on, slowing the cases after it.
"""
import json
import os
import signal
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

import omega_core  # noqa: E402  (what the runner loads, it loads before its first pause)

if len(sys.argv) > 1 and sys.argv[1] == "--version":
    print(f"omega-core {omega_core.version()}")
    sys.exit(0)


def pause():
    """Under the harness (`BREP_BENCH_WARM` set; SPEC.md, "A runner"), stops the runner until the
    harness continues it: once it has loaded and found its case, and once it has answered, so that
    the harness times the kernel alone, between the two."""
    if os.environ.get("BREP_BENCH_WARM") and hasattr(signal, "SIGSTOP"):
        sys.stdout.flush()
        os.kill(os.getpid(), signal.SIGSTOP)


# The watcher: reads the process group to watch from its first line, then waits for the rest of its
# input, which ends when the runner closes the pipe or is killed, and kills the group.
WATCHER = """
import os, signal, sys
group = int(sys.stdin.readline() or 0)
sys.stdin.read()
if group > 0:
    try:
        os.killpg(group, signal.SIGKILL)
    except OSError:
        pass
"""


def watcher():
    """A process that kills the process group it is sent once this runner's end of the
    pipe closes, however the runner ends. Started before the runner's first pause, so it is not
    timed."""
    read, write = os.pipe()
    w = subprocess.Popen([sys.executable, "-I", "-c", WATCHER], stdin=read, start_new_session=True,
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    os.close(read)
    return w, os.fdopen(write, "w")


def compile_watched(w, to_watcher, argv):
    """Run `argv` in a process group of its own, which the watcher kills if this runner is killed
    first; once it has exited, the watcher is ended without killing anything."""
    p = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         start_new_session=True)
    to_watcher.write(f"{p.pid}\n")
    to_watcher.flush()
    stdout, stderr = p.communicate()
    w.kill()
    w.wait()
    to_watcher.close()
    return subprocess.CompletedProcess(argv, p.returncode, stdout, stderr)


def source_of(case_id):
    """The path of a case's implementation: cases/<category>/<name_snake>.gsl."""
    category, _, name = case_id.partition("/")
    path = os.path.join(HERE, "cases", category, name.replace("-", "_") + ".gsl")
    if not (category and name) or not os.path.exists(path):
        sys.exit(f"no implementation of {case_id}")
    return path


def refusal(source):
    """Why a file that only refuses refuses: the paragraph of comments that begins `Refused:`,
    without it. None for a file that has code."""
    lines = [line.strip() for line in source.splitlines()]
    if any(line and not line.startswith("//") for line in lines):
        return None
    words = [line.lstrip("/").strip() for line in lines]
    start = next((i for i, line in enumerate(words) if line.startswith("Refused:")), None)
    if start is None:
        sys.exit("a file with no code must say why it refuses, in a paragraph beginning `Refused:`")
    paragraph = []
    for line in words[start:]:
        if not line:
            break
        paragraph.append(line)
    return " ".join(paragraph)[len("Refused:"):].strip()


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: run.py CASE OUT.stl")
    case_id, out_stl = sys.argv[1], sys.argv[2]
    path = source_of(case_id)
    with open(path) as f:
        why = refusal(f.read())
    gsl = omega_core.executable()
    w, to_watcher = watcher() if why is None else (None, None)
    pause()
    if why is not None:
        reply = {"status": "refused", "reason": why}
    else:
        done = compile_watched(w, to_watcher,
                               [gsl, "compile", "-t", "stl", "--no-meta", "-o", out_stl, path])
        if done.returncode != 0:
            sys.stderr.write(done.stderr)
            sys.exit(done.returncode)
        reply = {"status": "ok", "measured": "mesh"}
    print(json.dumps(reply))
    pause()


main()
