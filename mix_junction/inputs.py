"""Resolve selected human tumor targets onto reviewed human protein records."""

import json
import re
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
LENGTHS = {"I": range(8, 13), "II": range(12, 20)}
LIMIT = {"I": 0.5, "II": 1.0}
AUTO = "mix-original-windows-v1"


def need(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Target:
    label: str
    cls: str
    start: int  # zero-based, half-open internally
    end: int
    alleles: tuple
    core: int | None = None  # original candidate offset for a predicted II core
    windows: tuple = ()  # every supporting (start, end, allele), including the representative

    def evidence(self):
        return self.windows or tuple((self.start, self.end, a) for a in self.alleles)


@dataclass(frozen=True)
class Candidate:
    label: str
    seq: str
    n: str
    c: str
    targets: tuple
    protected: frozenset
    source: str


def human_refs(path):
    records = {}
    with path.open() as handle:
        groups = groupby(handle, lambda line: line.startswith(">"))
        for header, lines in groups:
            need(header, "Invalid reference FASTA")
            heading = next(lines).strip()
            body = next(groups, (None, ()))[1]
            seq = "".join(line.strip() for line in body)
            if heading.startswith(">sp|") and " OX=9606 " in heading + " ":
                acc = heading.split("|")[1]
                need(acc not in records, f"Duplicate reference {acc}")
                records[acc] = seq
    need(records, "Reference must contain reviewed UniProt Homo sapiens records (sp, OX=9606)")
    return records


def site(value):
    need(type(value) is int and value > 0, "Coordinates must be positive integers")
    return value


def make_candidate(row, refs, panel, *, scan=False):
    label = row["id"]
    need(isinstance(label, str) and re.fullmatch(r"[\w.-]+", label), "Invalid candidate id")
    parts = row["segments"]
    need(
        isinstance(parts, list) and len(parts) in (1, 2),
        f"{label}: expected one human segment or two fusion partners",
    )
    chunks = []
    coordinates = []
    for part in parts:
        acc = part["accession"]
        need(acc in refs, f"{label}: missing reviewed human reference {acc}")
        protein = refs[acc]
        start, end = site(part["start"]) - 1, site(part["end"])
        need(0 <= start < end <= len(protein), f"{label}: invalid reference coordinates")
        chunks.append(protein[start:end])
        coordinates.append(f"{acc}:{start + 1}-{end}")
    seq = list("".join(chunks))
    protected = set()
    if len(parts) == 2:
        protected.update((len(chunks[0]) - 1, len(chunks[0])))
    edit = row.get("substitution")
    if edit:
        pos = site(edit["position"]) - 1
        wt, alt = edit["from"], edit["to"]
        need(
            0 <= pos < len(seq) and seq[pos] == wt and len(alt) == 1 and alt in AA and wt != alt,
            f"{label}: reference/substitution mismatch",
        )
        seq[pos] = alt
        protected.add(pos)
    sequence = "".join(seq)
    need(
        sequence == row["sequence"] and set(sequence) <= set(AA),
        f"{label}: selected sequence disagrees with human mapping",
    )
    targets = []
    if scan:
        need(
            "targets" not in row, f"{label}: do not mix target annotations with automatic scanning"
        )
    for spec in () if scan else row["targets"]:
        cls = spec["class"]
        start, end = site(spec["start"]) - 1, site(spec["end"])
        alleles = tuple(spec["alleles"])
        need(
            cls in LENGTHS and 0 <= start < end <= len(seq) and end - start in LENGTHS[cls],
            f"{label}: invalid target coordinates/length",
        )
        need(
            alleles and len(set(alleles)) == len(alleles) and set(alleles) <= set(panel[cls]),
            f"{label}: invalid target HLA",
        )
        need(
            sequence[start:end] == spec["peptide"],
            f"{label}: target peptide disagrees with coordinates",
        )
        targets.append(Target(spec["id"], cls, start, end, alleles))
    need(
        scan or (targets and len({t.label for t in targets}) == len(targets)),
        f"{label}: unique named targets required",
    )
    if protected and not scan:
        need(
            any(all(t.start <= p < t.end for p in protected) for t in targets),
            f"{label}: a declared target must span the substitution/fusion",
        )
    first, last = parts[0], parts[-1]
    left = refs[first["accession"]][: first["start"] - 1][-3:]
    right = refs[last["accession"]][last["end"] : last["end"] + 3]
    return Candidate(
        label, sequence, left, right, tuple(targets), frozenset(protected), "+".join(coordinates)
    )


def read_input(path, reference):
    """The original API accepts only explicitly annotated candidates."""
    items, panel, _ = read_batch(path, reference, allow_scan=False)
    return items, panel


def is_test_panel(panel):
    """Recognize offline labels separately from predictor-compatible alleles."""
    return (
        isinstance(panel, dict)
        and set(panel) == {"I", "II"}
        and all(
            isinstance(values, list)
            and values
            and all(
                isinstance(value, str) and re.fullmatch(rf"TEST-{cls}-[0-9]{{2}}", value)
                for value in values
            )
            for cls, values in panel.items()
        )
    )


def read_batch(path, reference, *, allow_scan=True, offline=False):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    mode = data.get("target_selection", "annotated")
    need(mode == "annotated" or (allow_scan and mode == AUTO), "Invalid target selection mode")
    scan = mode == AUTO
    rows = data["candidates"]
    need(
        isinstance(rows, list) and 1 <= len(rows) <= 50,
        f"Received {len(rows)} candidates. Supported batch size is 1 to 50.",
    )
    need(data["scope"] == "human-tumor-antigens", "Expected human-tumor-antigens input")
    panel = data["hla"]
    need(
        set(panel) == {"I", "II"} and any(panel.values()),
        "Declare both HLA panels, with at least one allele",
    )
    for cls, alleles in panel.items():
        pattern = r"[ABC][0-9]{4,6}" if cls == "I" else r"D[A-Z0-9_]+"
        need(
            isinstance(alleles, list)
            and len(set(alleles)) == len(alleles)
            and (
                (offline and is_test_panel(panel)) or all(re.fullmatch(pattern, a) for a in alleles)
            ),
            f"Invalid predictor allele in class {cls}",
        )
    refs = human_refs(Path(reference))
    items = [make_candidate(row, refs, panel, scan=scan) for row in rows]
    need(len({r.label for r in items}) == len(rows), "Duplicate candidate id")
    return items, panel, scan
