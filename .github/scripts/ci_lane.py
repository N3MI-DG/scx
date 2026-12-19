#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Which CI lane a change runs (docs/02-testing.md 8a, "Lanes").

The case lab (crates/scx-lab) and its viewer (crates/scx-lab-view) are workspaces of their own
(root Cargo.toml `exclude`): the kernel does not depend on them. A change that touches only them
runs a light lane instead of the kernel's suites:

  lab-view  every changed path is under crates/scx-lab-view/: the viewer's workspace only.
  lab       every changed path is under crates/scx-lab/ or crates/scx-lab-view/, at least one
            under crates/scx-lab/: the lab's workspace, and the viewer's when the viewer changed
            or when the lab changed outside the files the viewer never builds in (the lab's own
            tests/ and baselines/): the viewer compiles the lab's library and its published cases.
  full      anything else (a kernel crate, root Cargo files, .github, xtask, docs, crates/scx-lab-pin,
            no change at all), and always for main and the merge gates (refs/heads/ci/gate-*) and
            for a request whose name ends in -full: exactly the run CI made before the lanes.

Usage: ci_lane.py [--ref REF] [-z] < paths
Reads the changed paths (one per line, or NUL-separated with -z; give a rename's old and new path
both) and prints `lane=`, `light=`, `lab=` and `view=` lines for $GITHUB_OUTPUT. `lab` and `view`
say whether the lab's and the viewer's jobs must run for the light lane; in the full lane they are
false and those jobs keep their own conditions. The coordinator's merge check runs this same file
from main's tree, so a lane PASS is accepted only while the branch's diff stays inside the lane.
"""
import sys

LAB = "crates/scx-lab/"
VIEW = "crates/scx-lab-view/"
# Lab files the viewer never builds in: the lab's own test programs and its pinned baselines.
VIEW_FREE = ("crates/scx-lab/tests/", "crates/scx-lab/baselines/")
FULL_REFS = ("refs/heads/main",)
FULL_PREFIXES = ("refs/heads/ci/gate-",)


def plain(path):
    """A repository-relative path with nothing that could step out of its directory."""
    parts = path.split("/")
    return bool(path) and not path.startswith("/") and all(p not in ("", ".", "..") for p in parts)


def decide(paths, ref=""):
    """(lane, lab, view) for the changed paths of a push or pull request to `ref`."""
    if ref in FULL_REFS or ref.startswith(FULL_PREFIXES) or ref.endswith("-full"):
        return ("full", False, False)
    paths = [p for p in paths if p != ""]
    if not paths:
        return ("full", False, False)
    lab, view, view_needed = False, False, False
    for p in paths:
        if not plain(p):
            return ("full", False, False)
        if p.startswith(VIEW):
            view = True
        elif p.startswith(LAB):
            lab = True
            if not p.startswith(VIEW_FREE):
                view_needed = True
        else:
            return ("full", False, False)
    if lab:
        return ("lab", True, view or view_needed)
    return ("lab-view", False, True)


def output(lane, lab, view):
    light = lane != "full"
    b = lambda x: "true" if x else "false"
    return f"lane={lane}\nlight={b(light)}\nlab={b(lab)}\nview={b(view)}\n"


def main(argv):
    ref, sep, it = "", "\n", iter(argv)
    for a in it:
        if a == "--ref":
            ref = next(it, "")
        elif a == "-z":
            sep = "\0"
        else:
            sys.stderr.write(__doc__)
            return 2
    data = sys.stdin.buffer.read().decode("utf-8", "surrogateescape")
    sys.stdout.write(output(*decide(data.split(sep), ref)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
