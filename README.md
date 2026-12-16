# Mix Junction Plans

English · [简体中文](README.zh-CN.md)　|　[Download the Linux test bundle](https://github.com/zhiran-gif/mix-junction-linux/releases/download/v0.1.0rc3/mix-test-0.1.0rc3.tar.gz) · [Example report](https://github.com/zhiran-gif/mix-junction-linux/releases/download/v0.1.0rc3/compare-en.html) · [PCM evidence data](data/pcm/)

Compare full-length plan A with optional plan B for a set of 1–50 mapped human tumour candidates. The program runs locally on Linux and saves A first. You decide whether to run rule 6 and which FASTA file to keep.

## Try the three-input example

To see both plans immediately, download [compare-en.html](https://github.com/zhiran-gif/mix-junction-linux/releases/download/v0.1.0rc3/compare-en.html) and open it in a browser. Switch languages with **English** and **中文**. Use **Back to A** to see the first step, then **View rule 6 results** to compare the two plans again.

To reproduce the result on Linux, download the [test bundle](https://github.com/zhiran-gif/mix-junction-linux/releases/download/v0.1.0rc3/mix-test-0.1.0rc3.tar.gz) and extract it into a fresh directory. The installer checks for Python 3.11–3.13 with venv and ensurepip. It uses a package index or a local cache for NumPy and SciPy.

```bash
tar -xzf mix-test-0.1.0rc3.tar.gz
cd mix-test-0.1.0rc3
bash test.sh check
bash test.sh install
bash test.sh demo
```

Open `result/report.html` to see A. To add B, run the following command in the same directory and reopen the report.

```bash
bash test.sh review
```

| Stage | Expected count | Length | Result |
|---|---|---|---|
| A · Rules 1–5 | 1 of 2 junctions passes | 69 aa | `result/A.fasta` |
| B · Optional rule 6 | 2 of 2 junctions pass | 80 aa | `result/preview/B.fasta` |

All three inputs appear in both plans. In B, Sample-3 is one residue shorter and the linkers contain 12 more residues in total. That makes the full chain 11 residues longer. The script verifies both exports and checks that A stays unchanged.

**One-command comparison** after installation

```bash
bash test.sh compare
```

Open `compare-en/report.html`. This runs both stages in a separate directory. The reports, test script and installed `mix-junction compare` command all use [the same three inputs](examples/demo/peptides.fasta). The offline test table uses TEST labels and simplified background values. See [example data notes](examples/NOTICE.md) for details. No predictor installation is needed for this example.

English is the default. Append `zh` to a test script command or use `--lang zh` with the CLI. The report can switch languages without changing the selected plan, expanded details or exported sequences.

## Install from source or wheel

From the source directory, with Python 3.11 or later, run the following commands.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
mix-junction --version
mix-junction compare --out out/compare
```

Alternatively, install the [wheel](https://github.com/zhiran-gif/mix-junction-linux/releases/download/v0.1.0rc3/tumor_junction_plans-0.1.0rc3-py3-none-any.whl) with `python -m pip install ./tumor_junction_plans-0.1.0rc3-py3-none-any.whl`. The three inputs ship inside the wheel. Open `out/compare/report.html` after running the comparison. On a headless server, transfer this single file to your workstation.

To run the two stages separately from the source checkout, use a new output directory.

```bash
bash examples/run-demo.sh --out out/demo
mix-junction preview out/demo --reference examples/demo/reference.fasta --scores examples/demo/scores.tsv.gz
mix-junction export out/demo --choice B --out out/selected.fasta
```

## Inputs

| Option | Expected file |
|---|---|
| `--fasta` | Candidate FASTA with a unique ID as the first word of each header |
| `--sources` | Tab-separated `id` and `accession` columns mapping each input. Optional `start`, `end`, `variant` disambiguate matches. A second source can use `accession2`, `start2`, `end2` |
| `--hla` | JSON with nonempty arrays named `I` and `II` |
| `--reference` | Local reviewed human UniProt FASTA with `sp|` and `OX=9606` in headers. Coordinates are one-based and inclusive |

For your own data, install licensed copies of [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) 2.2 and [MixMHC2pred](https://github.com/GfellerLab/MixMHC2pred) 2.0.RC on PATH or provide an authorized local Apptainer image with `--image`. Using an image requires Apptainer. These third-party programs are distributed separately. An offline table supplied with `--scores` must cover the same inputs, alleles and all queried windows. Missing scores stop the current stage.

Set the reference path. Set the second variable only if you use an image.

```bash
export TUMOR_JUNCTION_REFERENCE=/path/to/reviewed-human.fasta
export TUMOR_JUNCTION_IMAGE=/path/to/licensed-models.sif
```

## Review and choose

```bash
mix-junction run --fasta peptides.fasta --sources sources.tsv --hla hla.json --out out/run1
mix-junction preview out/run1
```

The first command runs up to five rules and keeps every input at full length. It can stop early if all junctions pass. Otherwise it returns the best full-length plan checked in this bounded search. Buttons let you switch between ties.

The second command is optional. Use the same reference and score source as for A. You can instead run `mix-junction open out/run1` and follow the local link to start the review. Press Ctrl+C to stop the local server. The offline report can show the corresponding command.

To request both stages in advance, append `--rule6` to `run` with a fresh output directory. It saves A before any review. If A has alerts, the review considers a one-residue terminal trim on one input. B must pass the full-chain junction checks, retain the affected targets for the original alleles and preserve the original core and marked positions. An interruption leaves A available. Retry with `preview`.

| File | Purpose |
|---|---|
| `report.html` | Offline bilingual report with details, differences and downloads |
| `A.fasta`, `originals.fasta` | Preferred full-length plan and all tied plans |
| `preview/B.fasta` | Optional alternative when available |
| `summary.json` | Status, junction counts, alerts and file paths |
| `result.json`, `junctions.tsv`, `windows.tsv.gz` | Full-length result, junction and window records |
| `preview/result.json` | Review status, attempts and retention evidence |

Use `mix-junction export out/run1 --choice B --out out/selected-b.fasta` to save an available B to a new file. A selects the first full-length plan. R2 and later IDs select ties. Regenerate the report with `mix-junction render out/run1`.

The `rule6` field in `summary.json` is `not_requested`, `not_needed`, `ineligible`, `none_found` or `available`. Exit code 0 means the command completed. Check the counts and status to determine the outcome. Input, environment or calculation errors return a nonzero status. The results describe predictions. Immune response requires experimental validation.

## Development

```bash
python -m unittest discover -s tests -v
python -m pip install build
python -m build
python tools/bundle.py
```

GitHub Actions tests the wheel outside the checkout on Linux. Project code is distributed under the [MIT license](LICENSE).
