# Mix Junction Plans

[中文](README.md) · [Download the bilingual v0.1.0rc2 release](https://github.com/zhiran-gif/mix-junction-linux/releases/tag/v0.1.0rc2)

Review local junction plans for 1–50 preselected human tumour candidates mapped to reference proteins. The program writes the full-length plan A first. Rule 6 is optional. If an alternative B passes all checks, the report lets you compare the two and download either one. All processing runs on your Linux host.

## See A and B first

Download and unpack `mix-test-0.1.0rc2.tar.gz`. Open `compare-en.html` directly in your browser. Select **View rule 6 results** to reveal both cards. Switch between English and 中文 at any time. The selected full-length plan and expanded details stay open. This preview works offline without installation.

| Test | Command inside the Linux bundle | Expected result |
|---|---|---|
| Three placeholder inputs | `bash test.sh compare en` | Simulated A 1/2 and B 2/2 with text downloads. No scoring runs |
| Three public inputs with offline scores | `bash test.sh demo en` | A 0/2, matching export and no rule 6 review yet |
| Optional review of the public result | `bash test.sh review en` | No eligible B. A is unchanged |

Extract into a fresh directory. The bundle checks for Python 3.11–3.13 with venv and ensurepip. Installation uses pip to obtain NumPy and SciPy from a cache or package index.

```bash
tar -xzf mix-test-0.1.0rc2.tar.gz
cd mix-test-0.1.0rc2
bash test.sh check en
bash test.sh install en
bash test.sh compare en
bash test.sh demo en
bash test.sh review en
source .venv/bin/activate
mix-junction --lang en --help
```

Use `--lang en` before or after a subcommand for English or `--lang zh` for Chinese. Chinese is the default. A new report inherits the language of the original run unless you override it. Custom titles and input IDs are preserved.

## Install from source and test offline

From the source directory, with Python 3.11 or later, run the following commands.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
mix-junction --version
mix-junction compare --out out/compare --lang en
bash examples/run-demo.sh --out out/demo --lang en
mix-junction preview out/demo --reference examples/demo/reference.fasta --scores examples/demo/scores.tsv.gz --lang en
mix-junction export out/demo --choice A --out out/chosen.fasta --lang en
```

Open `out/demo/report.html`. On a headless server you can transfer that single file to your workstation. **Keep reports private.** They may include sequences, HLA types and scores. Use the [example data notice](examples/NOTICE.md) for provenance and licensing.

To install just the wheel, use `python -m pip install /path/to/tumor_junction_plans-0.1.0rc2-py3-none-any.whl`. The wheel includes the interface simulation. The public score table and example script ship with the source and test bundles.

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
mix-junction run --fasta peptides.fasta --sources sources.tsv --hla hla.json --out out/run1 --lang en
mix-junction preview out/run1 --lang en
```

The first command runs up to five rules and keeps every input at full length. It can stop early if all junctions pass. Otherwise it returns the best full-length plan checked in this bounded search. Buttons let you switch between ties.

The second command is optional. Use the same reference and score source as for A. You can instead run `mix-junction open out/run1 --lang en` and follow the local link to start the review. Press Ctrl+C to stop the local server. The offline report can show the corresponding command.

To request both stages in advance, append `--rule6` to `run` with a fresh output directory. It saves A before any review. If A has alerts, the review considers a one-residue terminal trim on one input. B must pass the full-chain junction checks, retain the affected targets for the original alleles and preserve the original core and marked positions. An interruption leaves A available. Retry with `preview`.

| File | Purpose |
|---|---|
| `report.html` | Offline bilingual report with details, differences and downloads |
| `A.fasta`, `originals.fasta` | Preferred full-length plan and all tied plans |
| `preview/B.fasta` | Optional alternative when available |
| `summary.json` | Status, junction counts, alerts and file paths |
| `result.json`, `junctions.tsv`, `windows.tsv.gz` | Full-length result, junction and window records |
| `preview/result.json` | Review status, attempts and retention evidence |

Use `mix-junction export out/run1 --choice B --out out/selected-b.fasta --lang en` to save an available B to a new file. A selects the first full-length plan. R2 and later IDs select ties. Regenerate the report with `mix-junction render out/run1 --lang en`.

The `rule6` field in `summary.json` is `not_requested`, `not_needed`, `ineligible`, `none_found` or `available`. Exit code 0 means the command completed. Check the counts and status to determine the outcome. Input, environment or calculation errors return a nonzero status. The results describe predictions. Immune response requires experimental validation.

## Development

```bash
python -m unittest discover -s tests -v
python -m pip install build
python -m build
python tools/bundle.py
```

GitHub Actions tests the wheel outside the checkout on Linux. Project code is distributed under the [MIT license](LICENSE).
