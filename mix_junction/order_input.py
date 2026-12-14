"""Map the selected human FASTA entries before target discovery."""

import json

from .fasta_input import (
    map_peptide,
    normalize_panel,
    parse_fasta,
    read_human_reference,
    read_sources,
)
from .inputs import AUTO, is_test_panel, need
from .scoring import digest


def _match_ids(sequences, rows):
    missing = sequences.keys() - rows.keys()
    extra = rows.keys() - sequences.keys()
    need(not missing, "Missing annotations for FASTA IDs: " + ", ".join(sorted(missing)))
    need(not extra, "Annotation IDs absent from FASTA: " + ", ".join(sorted(extra)))


def _from_table(sequences, path, reference):
    sources = read_sources(path)
    _match_ids(sequences, sources)
    unresolved = []
    refs = read_human_reference(reference)
    candidates = []
    for label, seq in sequences.items():
        try:
            mapping = map_peptide(label, seq, sources[label], refs)
        except ValueError as exc:
            unresolved.append(str(exc))
            continue
        row = {
            "id": label,
            "segments": [
                {"accession": acc, "start": start, "end": end}
                for acc, start, end in mapping.segments
            ],
        }
        # Deletions are already represented by two retained reference segments.
        if len(mapping.segments) == 1 and mapping.variant:
            _, start, _ = mapping.segments[0]
            change = mapping.variant.removeprefix("p.")
            row["substitution"] = {
                "position": int(change[1:-1]) - start + 1,
                "from": change[0],
                "to": change[-1],
            }
        row["sequence"] = seq
        candidates.append(row)
    need(not unresolved, "Source review required before scoring:\n" + "\n".join(unresolved))
    return candidates


def stage_input(args, folder):
    sequences = parse_fasta(args.fasta)
    need(
        1 <= len(sequences) <= 50,
        f"Received {len(sequences)} candidates. Supported batch size is 1 to 50.",
    )
    raw = json.loads(args.hla.read_text(encoding="utf-8-sig"))
    if is_test_panel(raw):
        need(args.scores is not None, "TEST labels require the example --scores table.")
        panel = raw
    else:
        panel = normalize_panel(raw)
    candidates = _from_table(sequences, args.sources, args.reference)
    data = {
        "scope": "human-tumor-antigens",
        "hla": panel,
        "candidates": candidates,
        "target_selection": AUTO,
    }
    hashes = {key: digest(getattr(args, key)) for key in ("fasta", "sources", "hla", "reference")}
    (folder / "input_files.json").write_text(json.dumps(hashes, indent=2) + "\n", encoding="utf-8")
    path = folder / "input.json"
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return path
