"""Run the distributed example through the same commands as a local batch."""

from argparse import Namespace
from pathlib import Path


def example_options(folder, lang):
    package = Path(__file__).resolve().parent
    inputs = package / "example"
    if not inputs.is_dir():
        inputs = package.parent / "examples" / "demo"
    return Namespace(
        command="run",
        out=folder,
        lang=lang,
        workers=1,
        title=None,
        rule6=True,
        fasta=inputs / "peptides.fasta",
        sources=inputs / "sources.tsv",
        reference=inputs / "reference.fasta",
        hla=inputs / "hla.json",
        scores=inputs / "scores.tsv.gz",
        image=None,
    )
