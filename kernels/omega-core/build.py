#!/usr/bin/env python3
"""Build the brep-bench runner for omega-core from its source.

    python3 kernels/omega-core/build.py

omega-core is built at the commit `COMMIT` below, from `REPOSITORY`: checked out with its vendored
submodules into kernels/omega-core/upstream/, built into a wheel by its own tool/build-wheel.sh (the
`gsl` and `compile` programs, statically linked), and that wheel installed with pip, so the runner's
`import omega_core` finds them. It needs Go, Rust (cargo), cmake and Python's `build` package.
Standard library only.
"""
import glob
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
UPSTREAM = os.path.join(HERE, "upstream")
REPOSITORY = "https://github.com/Gradient-Control-Laboratories/omega-core"
# blake/bench-integration-4: omega-core's release v0.2.0 (f2f48d10) and blake/compile-mesh-booleans (gsl compile
# meshes mesh booleans by their plan)
COMMIT = "91e42f83015fa67ee63e1b220b79974827900892"


def git(*args):
    subprocess.run(["git", "-C", UPSTREAM, *args], check=True)


def main():
    have = subprocess.run(["git", "-C", UPSTREAM, "rev-parse", "HEAD"], capture_output=True,
                          text=True).stdout.strip() if os.path.isdir(os.path.join(UPSTREAM, ".git")) else ""
    if have != COMMIT:
        os.makedirs(UPSTREAM, exist_ok=True)
        if not have:
            git("init", "-q")
        git("fetch", "-q", "--depth", "1", REPOSITORY, COMMIT)
        git("checkout", "-q", "--detach", "FETCH_HEAD")
        git("submodule", "update", "-q", "--init", "--recursive", "--depth", "1")
    if subprocess.run(["bash", "tool/build-wheel.sh"], cwd=UPSTREAM).returncode != 0:
        sys.exit("build.py: omega-core's tool/build-wheel.sh failed")
    wheels = sorted(glob.glob(os.path.join(UPSTREAM, "dist", "omega_core-*.whl")), key=os.path.getmtime)
    if not wheels:
        sys.exit("build.py: tool/build-wheel.sh wrote no wheel to dist/")
    install = [sys.executable, "-m", "pip", "install", "--force-reinstall", "--no-deps", wheels[-1]]
    sys.exit(subprocess.run(install).returncode)


if __name__ == "__main__":
    main()
