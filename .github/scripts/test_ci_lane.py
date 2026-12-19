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


class Lanes(unittest.TestCase):
    def lane(self, paths, ref="refs/heads/ci/area-x-1"):
        return ci_lane.decide(paths, ref)

    def test_viewer_only_is_lab_view(self):
        self.assertEqual(self.lane([V, "crates/scx-lab-view/index.html", "crates/scx-lab-view/Cargo.lock"]), ("lab-view", False, True))
        self.assertEqual(self.lane(["crates/scx-lab-view/.cargo/config.toml"]), ("lab-view", False, True))

    def test_lab_tests_only_skip_the_viewer(self):
        self.assertEqual(self.lane([LT]), ("lab", True, False))
        self.assertEqual(self.lane([LT, LB]), ("lab", True, False))

    def test_lab_sources_and_cases_run_the_viewer_too(self):
        # the viewer compiles the lab's library and bundles its published cases (build.rs)
        self.assertEqual(self.lane([L]), ("lab", True, True))
        self.assertEqual(self.lane(["crates/scx-lab/cases/published.txt"]), ("lab", True, True))
        self.assertEqual(self.lane(["crates/scx-lab/Cargo.toml"]), ("lab", True, True))

    def test_lab_and_viewer_is_lab_with_the_viewer(self):
        self.assertEqual(self.lane([LT, V]), ("lab", True, True))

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
            self.assertEqual(self.lane([V, other]), ("full", False, False), other)
            self.assertEqual(self.lane([other, LT]), ("full", False, False), other)

    def test_odd_paths_are_full(self):
        for odd in ["crates/scx-lab-view/../scx-num/src/lib.rs", "/crates/scx-lab-view/x", "crates/scx-lab-view//x", "crates/scx-lab/./x"]:
            self.assertEqual(self.lane([odd]), ("full", False, False), odd)

    def test_no_change_is_full(self):
        self.assertEqual(self.lane([]), ("full", False, False))
        self.assertEqual(self.lane([""]), ("full", False, False))

    def test_main_gates_and_full_requests_are_full_whatever_changed(self):
        for ref in ["refs/heads/main", "refs/heads/ci/gate-1105", "refs/heads/ci/area-x-1-full"]:
            self.assertEqual(self.lane([V], ref), ("full", False, False), ref)
            self.assertEqual(self.lane([LT], ref), ("full", False, False), ref)
        # a branch merely named like main or a gate elsewhere is not one
        self.assertEqual(self.lane([V], "refs/heads/ci/area-gate-1"), ("lab-view", False, True))
        self.assertEqual(self.lane([V], ""), ("lab-view", False, True))

    def test_output_and_cli(self):
        self.assertEqual(ci_lane.output("lab", True, False), "lane=lab\nlight=true\nlab=true\nview=false\n")
        self.assertEqual(ci_lane.output("full", False, False), "lane=full\nlight=false\nlab=false\nview=false\n")
        for args, data, want in [
            (["-z", "--ref", "refs/heads/ci/x"], f"{V}\0{LT}\0", "lane=lab\nlight=true\nlab=true\nview=true\n"),
            ([], f"{V}\n", "lane=lab-view\nlight=true\nlab=false\nview=true\n"),
            (["--ref", "refs/heads/ci/gate-7"], f"{V}\n", "lane=full\nlight=false\nlab=false\nview=false\n"),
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
