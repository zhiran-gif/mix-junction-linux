"""Assemble the public Linux test bundle from an explicit list of release files."""

import hashlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "dist"
VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
WHEEL = f"tumor_junction_plans-{VERSION}-py3-none-any.whl"
BUNDLE = f"mix-test-{VERSION}"
FILES = [
    "LICENSE",
    "README.md",
    "README.en.md",
    "README.zh-CN.md",
    "examples/NOTICE.md",
    "examples/run-demo.sh",
    "examples/demo/peptides.fasta",
    "examples/demo/reference.fasta",
    "examples/demo/sources.tsv",
    "examples/demo/hla.json",
    "examples/demo/scores.tsv.gz",
]


def manifest(directory):
    entries = []
    for f in sorted(directory.rglob("*")):
        if f.is_file() and f != directory / "SHA256SUMS":
            entries.append(
                f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(directory)}"
            )
    (directory / "SHA256SUMS").write_text("\n".join(entries) + "\n", encoding="utf-8")


def bundle():
    with tempfile.TemporaryDirectory() as temp:
        base = Path(temp)
        folder = base / BUNDLE
        folder.mkdir()
        for f in FILES:
            target = folder / f
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / f, target)
        shutil.copyfile(ROOT / "tools/test.sh", folder / "test.sh")
        shutil.copyfile(DIST / WHEEL, folder / WHEEL)
        for lang in ("en", "zh"):
            subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "mix_junction",
                    "compare",
                    "--lang",
                    lang,
                    "--out",
                    str(base / lang),
                ],
                cwd=ROOT,
                check=True,
            )
            page = f"compare-{lang}.html"
            shutil.copyfile(base / lang / "report.html", folder / page)
            shutil.copyfile(folder / page, DIST / page)
        manifest(folder)
        with tarfile.open(DIST / f"{BUNDLE}.tar.gz", "w:gz") as archive:
            archive.add(folder, arcname=BUNDLE)
        manifest(DIST)


if __name__ == "__main__":
    bundle()
