# Written for solidcorex. Apache-2.0.
# The `lane` step of ci.yml's gate job, run as written with `git` and `gh` stubbed: which base it compares with, and
# that a request whose base does not read is full with every lab job. Needs bash and jq, as the step does.
import json
import os
import subprocess
import tempfile
import textwrap
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V = "crates/scx-lab-view/src/main.rs"
K = "crates/scx-num/src/lib.rs"
STUBS = {
    # FAKE_BASE: what the base ref reads as; "fail" is a remote that did not answer
    "git": '[ "$FAKE_BASE" = fail ] && exit 128\n[ -z "$FAKE_BASE" ] || printf "%s\\t%s\\n" "$FAKE_BASE" "$3"\n',
    # the compare: logs what it was asked, answers with FAKE_COMPARE, or fails without one
    "gh": 'echo "$2" >> asked\n[ -n "$FAKE_COMPARE" ] || exit 1\nprintf "%s" "$FAKE_COMPARE"\n',
}


def step():
    """The `run` script of the step with `id: lane`."""
    with open(os.path.join(ROOT, ".github/workflows/ci.yml"), encoding="utf-8") as f:
        lines = f.read().split("\n")
    at = lines.index("        run: |", lines.index("      - id: lane")) + 1
    end = next(i for i in range(at, len(lines)) if lines[i] and not lines[i].startswith(" " * 10))
    return textwrap.dedent("\n".join(lines[at:end]))


class LaneStep(unittest.TestCase):
    def go(self, ref, base="", files=None, event="push", **env):
        """(the step's lane outputs, what it asked compare for)"""
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(f"{d}/bin")
            for name, body in STUBS.items():
                with open(f"{d}/bin/{name}", "w", encoding="utf-8") as f:
                    f.write("#!/usr/bin/env bash\n" + body)
                os.chmod(f"{d}/bin/{name}", 0o755)
            os.makedirs(f"{d}/.github")
            os.symlink(os.path.join(ROOT, ".github/scripts"), f"{d}/.github/scripts")
            full = {
                **os.environ, "PATH": f"{d}/bin:{os.environ['PATH']}", "REPO": "o/r", "EVENT": event, "REF": ref,
                "GITHUB_SHA": "HEAD1", "PR_BASE": "", "PR_HEAD": "", "PR_NAME": "", "FAKE_BASE": base,
                "FAKE_COMPARE": "" if files is None else json.dumps({"files": files}),
                "GITHUB_OUTPUT": f"{d}/out", "GITHUB_STEP_SUMMARY": f"{d}/summary", **env,
            }
            r = subprocess.run(["bash", "-e", "-c", step()], cwd=d, env=full, capture_output=True, text=True, timeout=60)
            self.assertEqual(r.returncode, 0, r.stderr)
            with open(f"{d}/out", encoding="utf-8") as f:
                out = dict(l.split("=", 1) for l in f.read().split())
            asked = []
            if os.path.exists(f"{d}/asked"):
                with open(f"{d}/asked", encoding="utf-8") as f:
                    asked = f.read().split()
            return (out["lane"], out["lab"], out["view"], out["pin"]), asked

    def test_a_request_without_its_base_is_full_with_every_lab_job(self):
        for base in ("", "fail"):
            got, asked = self.go("refs/heads/ci/area-x-1", base, [{"filename": V}])
            self.assertEqual(got, ("full", "true", "true", "true"), base)
            self.assertEqual(asked, [], "compared with another base")

    def test_a_request_is_compared_with_its_own_base(self):
        got, asked = self.go("refs/heads/ci/area-x-1", "BASE1", [{"filename": V}])
        self.assertEqual(got, ("lab-view", "false", "true", "false"))
        self.assertEqual(asked, ["repos/o/r/compare/BASE1...HEAD1?per_page=1"])

    def test_an_ordinary_push_is_compared_with_main(self):
        got, asked = self.go("refs/heads/fix", "fail", [{"filename": K}])
        self.assertEqual(got, ("full", "false", "false", "false"))
        self.assertEqual(asked, ["repos/o/r/compare/main...HEAD1?per_page=1"])

    def test_a_pull_request_is_compared_with_its_base(self):
        env = {"PR_BASE": "B2", "PR_HEAD": "H2", "PR_NAME": "Lab-fix"}
        got, asked = self.go("refs/pull/7/merge", "", [{"filename": K}], "pull_request", **env)
        self.assertEqual(got, ("full", "true", "true", "true"))
        self.assertEqual(asked, ["repos/o/r/compare/B2...H2?per_page=1"])

    def test_both_sides_of_a_rename_count(self):
        got, _ = self.go("refs/heads/ci/area-x-1", "B", [{"filename": K, "previous_filename": V}])
        self.assertEqual(got, ("full", "false", "true", "false"))

    def test_no_answer_or_too_many_files_is_every_lab_job(self):
        for files in (None, [{"filename": K}] * 300):
            self.assertEqual(self.go("refs/heads/ci/area-x-1", "B", files)[0], ("full", "true", "true", "true"))

    def test_a_gate_asks_nothing(self):
        for ref, asked in (("refs/heads/ci/gate-9", 0), ("refs/heads/ci/Gate-9", 1)):
            got = self.go(ref, "B", [{"filename": K}])
            self.assertEqual((got[0], len(got[1])), (("full", "true", "true", "true"), asked))


if __name__ == "__main__":
    unittest.main()
