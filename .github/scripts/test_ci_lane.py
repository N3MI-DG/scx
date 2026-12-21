# Written for solidcorex. Apache-2.0.
# The path rules of ci_lane.py. Run: python3 -m unittest discover -s .github/scripts -p 'test_*.py'
import io
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_lane  # noqa: E402

V = "crates/scx-lab-view/src/main.rs"
L = "crates/scx-lab/src/lib.rs"
LT = "crates/scx-lab/tests/named.rs"
LB = "crates/scx-lab/baselines/a.json"
P = "crates/scx-lab-pin/src/main.rs"
K = "crates/scx-num/src/lib.rs"


class Lanes(unittest.TestCase):
    def lane(self, paths, ref="refs/heads/ci/area-x-1"):
        return ci_lane.decide(paths, ref)

    def test_viewer_only_is_lab_view(self):
        self.assertEqual(self.lane([V, "crates/scx-lab-view/index.html", "crates/scx-lab-view/Cargo.lock"]), ("lab-view", False, True, False))
        self.assertEqual(self.lane(["crates/scx-lab-view/.cargo/config.toml"]), ("lab-view", False, True, False))

    def test_lab_tests_only_skip_the_viewer(self):
        self.assertEqual(self.lane([LT]), ("lab", True, False, False))
        self.assertEqual(self.lane([LT, LB]), ("lab", True, False, False))

    def test_lab_sources_and_cases_run_the_viewer_too(self):
        # the viewer compiles the lab's library and bundles its published cases (build.rs)
        self.assertEqual(self.lane([L]), ("lab", True, True, False))
        self.assertEqual(self.lane(["crates/scx-lab/cases/published.txt"]), ("lab", True, True, False))
        self.assertEqual(self.lane(["crates/scx-lab/Cargo.toml"]), ("lab", True, True, False))

    def test_lab_and_viewer_is_lab_with_the_viewer(self):
        self.assertEqual(self.lane([LT, V]), ("lab", True, True, False))

    def test_anything_else_is_full(self):
        for other in [
            "crates/scx-num/src/lib.rs",
            "crates/scx-lab-pin/src/main.rs",  # links the pin: never in a light lane
            "crates/scx-labx/src/lib.rs",
            "crates/scx-lab",  # the directory entry itself, not a file under it
            "Cargo.toml",
            "Cargo.lock",
            ".github/workflows/ci.yml",
            ".github/scripts/ci_lane.py",
            "xtask/src/main.rs",
            "docs/02-testing.md",
            "layers.txt",
            "rust-toolchain.toml",
        ]:
            self.assertEqual(self.lane([V, other])[0], "full", other)
            self.assertEqual(self.lane([other, LT])[0], "full", other)

    def test_full_lane_runs_the_lab_jobs_the_paths_reach(self):
        for paths, jobs in [
            ([K], (False, False, False)),
            ([K, "docs/02-testing.md", ".github/workflows/ci.yml"], (False, False, False)),
            ([K, L], (True, True, True)),
            ([K, "crates/scx-lab/cases/box.points"], (True, True, True)),
            ([K, LT, LB], (True, False, False)),
            ([K, V], (False, True, False)),
            ([P], (False, True, True)),  # the viewer links the pin comparison
            ([P, LT], (True, True, True)),
            ([K, "crates/scx-labx/src/lib.rs"], (True, True, True)),
            ([K, "crates/scx-lab"], (True, True, True)),
        ]:
            for order in (paths, paths[::-1]):
                self.assertEqual(self.lane(order), ("full", *jobs), order)

    def test_doubt_runs_every_lab_job(self):
        for odd in ["crates/scx-lab-view/../scx-num/src/lib.rs", "/crates/scx-lab-view/x", "crates/scx-lab-view//x", "crates/scx-lab/./x"]:
            self.assertEqual(self.lane([odd]), ("full", True, True, True), odd)
            self.assertEqual(self.lane([K, odd]), ("full", True, True, True), odd)
        self.assertEqual(self.lane([]), ("full", True, True, True))
        self.assertEqual(self.lane([""]), ("full", True, True, True))

    def test_main_and_gates_whatever_changed(self):
        for paths in ([V], [LT], [K], []):
            self.assertEqual(self.lane(paths, "refs/heads/ci/gate-1105"), ("full", True, True, True))
            # main writes the lab's and the viewer's build disks; lab-pin ran on the gate
            self.assertEqual(self.lane(paths, "refs/heads/main"), ("full", True, True, False))
        # a branch merely named like main or a gate elsewhere is not one
        self.assertEqual(self.lane([V], "refs/heads/ci/area-gate-1"), ("lab-view", False, True, False))
        self.assertEqual(self.lane([K], "refs/heads/ci/area-gate-1"), ("full", False, False, False))
        self.assertEqual(self.lane([V], ""), ("lab-view", False, True, False))

    def test_a_full_request_keeps_the_path_rules(self):
        ref = "refs/heads/ci/area-x-1-full"
        self.assertEqual(self.lane([V], ref), ("full", False, True, False))
        self.assertEqual(self.lane([LT], ref), ("full", True, False, False))
        self.assertEqual(self.lane([K], ref), ("full", False, False, False))

    def test_a_name_only_adds_lab_jobs(self):
        every = ("full", True, True, True)
        self.assertEqual(self.lane([K], "refs/heads/ci/area-lab-x-1"), every)
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "lab-fix"), every)
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "fix"), ("full", False, False, False))
        self.assertEqual(ci_lane.decide([K, L], "refs/pull/7/merge", "fix"), every)
        # a light lane stays as its paths say
        self.assertEqual(self.lane([LT], "refs/heads/ci/area-lab-x-1"), ("lab", True, False, False))

    def test_output_and_cli(self):
        self.assertEqual(ci_lane.output("lab", True, False, False), "lane=lab\nlight=true\nlab=true\nview=false\npin=false\n")
        self.assertEqual(ci_lane.output("full", True, True, True), "lane=full\nlight=false\nlab=true\nview=true\npin=true\n")
        for args, data, want in [
            (["-z", "--ref", "refs/heads/ci/x"], f"{V}\0{LT}\0", "lane=lab\nlight=true\nlab=true\nview=true\npin=false\n"),
            ([], f"{V}\n", "lane=lab-view\nlight=true\nlab=false\nview=true\npin=false\n"),
            (["--ref", "refs/heads/ci/gate-7"], f"{V}\n", "lane=full\nlight=false\nlab=true\nview=true\npin=true\n"),
            (["--ref", "refs/pull/7/merge", "--head", "lab-x"], f"{K}\n", "lane=full\nlight=false\nlab=true\nview=true\npin=true\n"),
            ([], "", "lane=full\nlight=false\nlab=true\nview=true\npin=true\n"),
        ]:
            stdin, stdout = sys.stdin, sys.stdout
            sys.stdin = io.TextIOWrapper(io.BytesIO(data.encode()))
            sys.stdout = io.StringIO()
            try:
                self.assertEqual(ci_lane.main(args), 0)
                self.assertEqual(sys.stdout.getvalue(), want)
            finally:
                sys.stdin, sys.stdout = stdin, stdout


if __name__ == "__main__":
    unittest.main()
