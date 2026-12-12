#!/usr/bin/env bash
set -euo pipefail
demo="$(cd -- "$(dirname -- "$0")/demo" && pwd)"
exec mix-junction run --fasta "$demo/peptides.fasta" \
    --sources "$demo/sources.tsv" --hla "$demo/hla.json" \
    --reference "$demo/reference.fasta" --scores "$demo/scores.tsv.gz" \
    --title "公开示例" "$@"
