"""End-to-end file handling, public demo and isolated workflow decision tests."""

import contextlib
import hashlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from mix_junction import cli, plans
from mix_junction.run_batch import digest

DEMO = Path(__file__).resolve().parent / "fixtures/no-alternative"
SCORING = ["--reference", str(DEMO / "reference.fasta"), "--scores", str(DEMO / "scores.tsv.gz")]
INPUT = [
    "--fasta",
    str(DEMO / "peptides.fasta"),
    "--sources",
    str(DEMO / "sources.tsv"),
    "--hla",
    str(DEMO / "hla.json"),
    *SCORING,
]


def read(path):
    return json.loads(path.read_text())


class Commands(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.out = self.root / "results in space"
        self.run_args = ["run", *INPUT, "--out", str(self.out)]

    def invoke(self, *args, success=True):
        out, err = io.StringIO(), io.StringIO()
        old_mask = os.umask(0o077)
        try:
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                status = cli.main(list(args))
        finally:
            os.umask(old_mask)
        self.assertEqual(status, 0 if success else 1, err.getvalue() or out.getvalue())

    def test_default_then_review_and_export(self):
        self.invoke(*self.run_args, "--title", "</script><script>alert(0)</script>")
        self.assertFalse((self.out / "preview").exists())
        self.assertEqual(read(self.out / "summary.json")["rule6"], "not_requested")
        self.assertNotIn("</script><script>alert(0)", (self.out / "report.html").read_text())
        files = {f: digest(self.out / f) for f in ["A.fasta", "result.json", "junctions.tsv"]}
        self.invoke("preview", str(self.out), *SCORING)
        initial = read(self.out / "summary.json")
        self.assertIn(initial["rule6"], ["ineligible", "none_found"])
        self.assertIsNone(initial["B"])
        self.assertFalse((self.out / "preview/B.fasta").exists())
        self.invoke("preview", str(self.out))
        self.invoke(
            "export",
            str(self.out),
            "--choice",
            "B",
            "--out",
            str(self.root / "no.fasta"),
            success=False,
        )
        self.assertFalse((self.root / "no.fasta").exists())
        self.assertEqual(files, {f: digest(self.out / f) for f in files})
        self.invoke("export", str(self.out), "--choice", "A", "--out", str(self.root / "A.fasta"))
        self.assertEqual(files["A.fasta"], digest(self.root / "A.fasta"))
        self.invoke(
            "export",
            str(self.out),
            "--choice",
            "A",
            "--out",
            str(self.root / "A.fasta"),
            success=False,
        )
        self.invoke(*self.run_args, success=False)

    def test_short_circuit(self):
        fasta = self.root / "one.fa"
        fasta.write_text("\n".join((DEMO / "peptides.fasta").read_text().splitlines()[:2]) + "\n")
        sources = self.root / "one.tsv"
        sources.write_text("\n".join((DEMO / "sources.tsv").read_text().splitlines()[:2]) + "\n")
        with patch.object(cli, "preview", side_effect=AssertionError("unexpected review")):
            self.invoke(*self.run_args, "--fasta", str(fasta), "--sources", str(sources), "--rule6")
        self.assertEqual(read(self.out / "summary.json")["rule6"], "not_needed")
        self.assertFalse((self.out / "preview").exists())

    def test_interrupted_preview_keeps_a(self):
        def interrupt(*args):
            self.assertTrue((self.out / "A.fasta").is_file())
            self.assertTrue((self.out / "report.html").is_file())
            raise RuntimeError("test failure")

        with patch.object(plans, "assess", side_effect=interrupt):
            self.invoke(*self.run_args, "--rule6", success=False)
        self.assertFalse((self.out / "preview").exists())
        self.invoke("preview", str(self.out), *SCORING)
        self.assertIsNone(read(self.out / "summary.json")["B"])

    def test_changed_input_blocked(self):
        self.invoke(*self.run_args)
        (self.out / "input.json").write_text("{}")
        self.invoke("preview", str(self.out), *SCORING, success=False)
        self.assertFalse((self.out / "preview").exists())

    def test_two_files_and_relocation(self):
        # A stub isolates export and page handling from the research models.
        def verified_stub(work, original, *_):
            self.assertTrue((self.out / "report.html").is_file())
            base = original["routes"][0]
            last = base["order"][-1]
            seq = base["sequence"][:-1]
            sample = next(
                r["sequence"]
                for r in read(self.out / "input.json")["candidates"]
                if r["id"] == last
            )
            route = {
                **base,
                "name": "B",
                "trim": [last, "C"],
                "passed": base["total"],
                "alerts": [],
                "sequence": seq,
                "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
            }
            with (work / "junctions.tsv").open("w") as f:
                f.write(
                    "route\tjunction\tleft\tright\tmin_I\tmin_II\talerts_I\talerts_II\tpassed\n"
                )
                for j, (left, right) in enumerate(zip(base["order"], base["order"][1:]), 1):
                    f.write(f"B\t{j}\t{left}\t{right}\t\t\t0\t0\t1\n")
            return dict(
                status="available",
                route=route,
                attempts=[],
                original_candidate=sample,
                original_length=len(sample),
                evidence=[
                    dict(
                        passed=True,
                        same_core=True,
                        original="TEST",
                        retained="TES",
                        allele="fixture",
                        core="TEST",
                        rank=0.1,
                        original_rank=0.2,
                    )
                ],
                junctions_sha256=digest(work / "junctions.tsv"),
            )

        with patch.object(plans, "assess", side_effect=verified_stub):
            self.invoke(*self.run_args, "--rule6")
        moved = self.root / "moved"
        self.out.rename(moved)
        self.invoke("preview", str(moved))
        self.invoke("render", str(moved))
        summary = read(moved / "summary.json")
        for key in ("A", "B"):
            chosen = self.root / (key + ".fa")
            self.invoke("export", str(moved), "--choice", key, "--out", str(chosen))
            self.assertEqual(digest(chosen), digest(moved / summary[key]["file"]))
        self.assertNotEqual(digest(self.root / "A.fa"), digest(self.root / "B.fa"))
        wrong = read(moved / "preview/result.json")
        wrong["parent_sha256"] = "wrong"
        (moved / "preview/result.json").write_text(json.dumps(wrong))
        self.invoke("render", str(moved), success=False)


if __name__ == "__main__":
    unittest.main()
