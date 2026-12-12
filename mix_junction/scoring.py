"""Read complete per-allele ranks or invoke separately installed predictors."""

import csv
import gzip
import hashlib
import math
import re
import subprocess
import tempfile
from pathlib import Path

from .inputs import need


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def result(rank, offset):
    number = float(rank)
    need(math.isfinite(number) and 0 <= number <= 100, f"Invalid percentile rank {rank}")
    return number, int(offset) if offset not in (None, "") else None


class Scores:
    def __init__(self, panel, table=None, image=None, programs=None):
        self.panel = panel
        self.image = str(Path(image).resolve()) if image else None
        self.programs = programs or {"I": "MixMHCpred", "II": "MixMHC2pred"}
        self.data = {}
        self.table = table
        self.meta = {"mode": "table" if table else "predictors", "models": {}}
        if table:
            self.meta["sha256"] = digest(table)
            opener = gzip.open if str(table).endswith(".gz") else open
            with opener(table, "rt") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    cls, allele = r["class"], r["allele"]
                    if allele not in panel[cls]:
                        continue
                    self.model(cls, r["model"])
                    rows = self.data.setdefault((cls, r["peptide"], r["context"]), {})
                    need(allele not in rows, "Duplicate allele score in table")
                    rows[allele] = result(r["rank"], r["core_start"])

    def model(self, cls, version):
        prefix = {"I": "MixMHCpred", "II": "MixMHC2pred"}[cls]
        need(
            re.fullmatch(re.escape(prefix) + r"\s+v?\d[\w.-]*", version, re.I),
            f"Expected a {prefix} name and version, got {version!r}",
        )
        previous = self.meta["models"].setdefault(cls, version)
        need(previous == version, f"Mixed model versions for {cls}")

    def ensure(self, keys):
        fresh = {
            k for k in keys if k not in self.data or self.data[k].keys() != set(self.panel[k[0]])
        }
        if fresh and self.table:
            raise ValueError(
                f"Missing complete score evidence for {len(fresh)} queries, e.g. {min(fresh)}"
            )
        for cls in self.panel:
            queries = sorted((p, c) for k, p, c in fresh if k == cls)
            for start in range(0, len(queries), 6000):
                self._predict(cls, queries[start : start + 6000])

    def _predict(self, cls, queries):
        alleles = self.panel[cls]
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "input").write_text(
                "".join(p + ("\t" + c if c else "") + "\n" for p, c in queries)
            )
            command = []
            if self.image:
                command = [
                    "apptainer",
                    "exec",
                    "--bind",
                    f"{work}:/work",
                    "--pwd",
                    "/work",
                    self.image,
                ]
            command += [self.programs[cls], "-i", "input", "-o", "output", "-a"]
            command += [",".join(alleles)] if cls == "I" else alleles
            process = subprocess.run(command, cwd=work, capture_output=True, text=True)
            need(
                process.returncode == 0 and (work / "output").is_file(),
                f"Class {cls} prediction failed: {(process.stderr or process.stdout)[-1200:]}",
            )
            found = set()
            with (work / "output").open() as handle:
                lines = iter(handle)
                for line in lines:
                    if line.startswith("#"):
                        version = re.search(r"Output from (MixMHC2?pred) \(v([^()]+)\)", line)
                        if version:
                            self.model(cls, " ".join(version.groups()))
                        continue
                    reader = csv.DictReader(
                        lines, fieldnames=line.rstrip("\r\n").split("\t"), delimiter="\t"
                    )
                    for r in reader:
                        p, c = r["Peptide"], r.get("Context", "")
                        need((p, c) not in found, f"Duplicate {cls} predictor row")
                        found.add((p, c))
                        self.data[cls, p, c] = {
                            a: result(r["%Rank_" + a], r.get("CoreP1_" + a)) for a in alleles
                        }
                    break
            need(found == set(queries), f"Incomplete {cls} predictor output")
            need(cls in self.meta["models"], f"Missing model version in class {cls} output")
