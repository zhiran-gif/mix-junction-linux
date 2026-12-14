"""Language choices affect presentation only."""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from mix_junction import cli

DEMO = Path(__file__).resolve().parents[1] / "examples/demo"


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

    def test_compare_is_labelled_and_isolated(self):
        payloads = []
        for lang in ("zh", "en"):
            dest = self.root / lang
            self.call("compare", "--out", dest, "--lang", lang)
            self.assertEqual(list(dest.iterdir()), [dest / "report.html"])
            payload = page(dest)
            self.assertTrue(payload["demo"])
            self.assertEqual(payload.pop("lang"), lang)
            self.assertEqual(payload["size"], 3)
            a, b = payload["routes"][0], payload["review"]["route"]
            self.assertEqual((a["passed"], b["passed"], a["total"], b["total"]), (1, 2, 2, 2))
            self.assertEqual((len(a["sequence"]), len(b["sequence"])), (69, 80))
            self.assertFalse(set(a["sequence"] + b["sequence"]) - set("123-"))
            self.assertNotIn("evidence", payload["review"])
            payloads.append(payload)
            self.call("compare", "--out", dest, code=1)
        self.assertEqual(*payloads)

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
