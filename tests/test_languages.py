"""Language choices affect presentation only."""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from mix_junction import cli

DEMO = Path(__file__).resolve().parent / "fixtures/no-alternative"


def page(folder):
    markup = (folder / "report.html").read_text(encoding="utf-8")
    return json.loads(
        markup.split('<script id="payload" type="application/json">')[1].split("</script>")[0]
    )


class Languages(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.addCleanup(os.umask, os.umask(0o077))

    def call(self, *argv, code=0):
        output = io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
            status = cli.main([str(arg) for arg in argv])
        self.assertEqual(status, code, output.getvalue())
        return output.getvalue()

    def test_compare_runs_the_example(self):
        dest = self.root / "compare"
        log = self.call("compare", "--out", dest)
        self.assertIn("Rule 5: 1/2", log)
        self.assertIn("B  2/2", log)
        payload = page(dest)
        self.assertEqual(payload["lang"], "en")
        self.assertTrue(payload["example"])
        self.assertEqual(payload["size"], 3)
        a, b = payload["routes"][0], payload["review"]["route"]
        self.assertEqual((a["passed"], b["passed"], a["total"], b["total"]), (1, 2, 2, 2))
        self.assertEqual((len(a["sequence"]), len(b["sequence"])), (69, 80))
        self.assertRegex(a["sequence"], r"^[ACDEFGHIKLMNPQRSTVWY]+$")
        self.assertTrue(payload["review"]["evidence"])
        self.assertTrue(
            all(row["allele"].startswith("TEST-II-") for row in payload["review"]["evidence"])
        )
        self.assertTrue((dest / "preview/B.fasta").exists())
        self.call("compare", "--out", dest, code=1)
        self.call("render", dest, "--lang", "zh")
        self.assertEqual(page(dest), dict(payload, lang="zh"))

    def test_test_labels_are_offline_only(self):
        from mix_junction.demo import example_options
        from mix_junction.inputs import read_batch
        from mix_junction.order_input import stage_input

        options = example_options(self.root / "run", "en")
        path = stage_input(options, self.root)
        with self.assertRaisesRegex(ValueError, "Invalid predictor allele"):
            read_batch(path, options.reference)
        options.scores = None
        with self.assertRaisesRegex(ValueError, "TEST labels require"):
            stage_input(options, self.root)

    def test_language_inheritance(self):
        folder = self.root / "result"
        scores = ["--scores", DEMO / "scores.tsv.gz", "--reference", DEMO / "reference.fasta"]
        self.call(
            "--lang",
            "en",
            "run",
            "--out",
            folder,
            "--fasta",
            DEMO / "peptides.fasta",
            "--sources",
            DEMO / "sources.tsv",
            "--hla",
            DEMO / "hla.json",
            *scores,
        )
        self.assertEqual(page(folder)["lang"], "en")
        self.assertIsNone(page(folder)["title"])
        self.call("preview", folder, *scores)
        self.assertEqual(page(folder)["lang"], "en")
        old = [(folder / name).read_bytes() for name in ("A.fasta", "summary.json", "result.json")]
        self.call("render", folder, "--lang", "zh")
        self.assertEqual(page(folder)["lang"], "zh")
        self.assertEqual(
            old,
            [(folder / name).read_bytes() for name in ("A.fasta", "summary.json", "result.json")],
        )
        error = self.call(
            "export", folder, "--choice", "B", "--out", self.root / "B", "--lang", "en", code=1
        )
        self.assertIn("no verified B", error)
        self.assertNotRegex(error, r"[\u4e00-\u9fff]")
