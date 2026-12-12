"""Locate selected human tumor peptides on a local reviewed human UniProt reference.

FASTA IDs are the first word of each title. Source TSV columns are id and
accession, optionally start/end (one-based, inclusive reference coordinates),
variant (p.G12D, p.E746del or p.E746_A750del), and accession2/start2/end2
for explicitly mapped two-segment peptides. Deletion start/end coordinates
span the entire reference interval including the deleted residues.
"""

import csv
import re
from bisect import bisect_right
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

from .inputs import AA, need


class AmbiguousMapping(ValueError):
    """More than one mapping fits the information supplied."""


class UnmappedPeptide(ValueError):
    """The peptide cannot be reconstructed from the stated human source."""


@dataclass(frozen=True)
class SourceMapping:
    label: str
    seq: str
    segments: tuple[tuple[str, int, int], ...]  # 1-based, inclusive on each accession
    variant: str = ""  # protein-relative difference, inferred or explicitly confirmed


def _records(path):
    heading = None
    parts = []
    with Path(path).open(encoding="utf-8-sig") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if heading is not None:
                    need(parts, f"Empty FASTA record {heading.split()[0]}")
                    yield heading, "".join(parts)
                heading = line[1:].strip()
                need(heading, f"Empty FASTA id on line {number}")
                parts = []
            else:
                need(heading is not None, f"Missing FASTA header before line {number}")
                parts.append(line.upper())
    if heading is not None:
        need(parts, f"Empty FASTA record {heading.split()[0]}")
        yield heading, "".join(parts)


def parse_fasta(path):
    """Read all peptide sequences in input order; reject duplicate or empty ids."""
    sequences = {}
    for heading, seq in _records(path):
        label = heading.split()[0]
        need(label not in sequences, f"Duplicate peptide FASTA id {label}")
        need(set(seq) <= set(AA), f"{label}: invalid peptide character")
        sequences[label] = seq
    need(sequences, "Empty peptide FASTA")
    return sequences


def read_human_reference(path):
    """Select Swiss-Prot records with human taxonomy from the provided reference."""
    refs = {}
    for heading, seq in _records(path):
        fields = heading.split()[0].split("|")
        taxa = re.findall(r"(?:^|\s)OX=(\S+)", heading)
        if len(fields) != 3 or fields[0] != "sp" or taxa != ["9606"]:
            continue
        acc = fields[1]
        need(acc and acc not in refs, f"Duplicate or empty reviewed human accession {acc!r}")
        need(seq.isascii() and seq.isalpha(), f"Invalid protein sequence for {acc}")
        refs[acc] = seq
    need(refs, "Reference must contain reviewed human UniProt records (sp, OX=9606)")
    return refs


def source_rows(path, extra_columns=()):
    required = {"id", "accession"}
    optional = {"start", "end", "variant", "accession2", "start2", "end2"}
    required.update(extra_columns)
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        missing = required - set(fields)
        extra = set(fields) - required - optional
        need(not missing, f"Missing source TSV columns: {', '.join(sorted(missing))}")
        need(not extra, f"Unknown source TSV columns: {', '.join(sorted(extra))}")
        need(len(set(fields)) == len(fields), "Duplicate source TSV column name")
        for row in reader:
            need(None not in row, f"Too many source TSV values on line {reader.line_num}")
            row = {key: (value or "").strip() for key, value in row.items()}
            need(
                row["id"] and row["accession"],
                f"Missing id or accession on source TSV line {reader.line_num}",
            )
            yield row


def read_sources(path):
    sources = {}
    for row in source_rows(path):
        label = row["id"]
        need(label not in sources, f"Duplicate source row for {label}")
        sources[label] = row
    return sources


def _allele(value, cls):
    need(isinstance(value, str), f"Invalid HLA class {cls} allele {value!r}")
    value = value.strip().upper().removeprefix("HLA-")
    if cls == "I":
        fields = re.fullmatch(r"([ABC])\*?(\d{2,3}):(\d{2,3})", value)
        if fields:
            return "".join(fields.groups())
        need(re.fullmatch(r"[ABC]\d{4,6}", value), f"Invalid HLA class I allele {value!r}")
        return value
    names = []
    for chain in re.split(r"__|/", value):
        pattern = r"(DRB[1345]|DP[AB]1|DQ[AB]1)[*_](\d{2,3})[:_](\d{2,3})"
        match = re.fullmatch(pattern, chain.removeprefix("HLA-"))
        need(match, f"Invalid HLA class II allele {value!r}")
        names.append("_".join(match.groups()))
    genes = [name.split("_")[0] for name in names]
    need(
        len(genes) == 1 or genes in (["DPA1", "DPB1"], ["DQA1", "DQB1"]),
        f"Invalid HLA chain pair {value!r}",
    )
    return "__".join(names)


def normalize_panel(panel):
    """Normalize the entered class I and II HLA alleles without inferring types."""
    need(isinstance(panel, dict) and set(panel) == {"I", "II"}, "Provide HLA panels named I and II")
    result = {}
    for cls, values in panel.items():
        need(isinstance(values, (list, tuple)), f"Use a list of HLA class {cls} alleles")
        alleles = [_allele(value, cls) for value in values]
        need(len(set(alleles)) == len(alleles), f"Duplicate HLA class {cls} allele")
        result[cls] = alleles
    need(any(result.values()), "Provide at least one HLA allele")
    return result


def _occurrences(sequence, fragment):
    start = sequence.find(fragment)
    while start >= 0:
        yield start
        start = sequence.find(fragment, start + 1)


def _span(row, protein, suffix=""):
    start, end = (row.get(key + suffix) for key in ("start", "end"))
    if start in (None, "") and end in (None, ""):
        return None
    label = row["id"]
    need(
        str(start).isdecimal() and str(end).isdecimal(),
        f"{label}: supply start{suffix} and end{suffix} as positive integers",
    )
    lo, hi = int(start) - 1, int(end)
    need(0 <= lo < hi <= len(protein), f"{label}: source coordinates out of range")
    return lo, hi  # half-open internally


def _deletion(protein, accession, start, first, after, end):
    # [first, after) is deleted from the reference. Both outer pieces are nonempty.
    change = f"{protein[first]}{first + 1}"
    if after - first > 1:
        change += f"_{protein[after - 1]}{after}"
    return ((accession, start + 1, first), (accession, after + 1, end)), f"p.{change}del"


def _variant_hits(protein, peptide, accession, variant, label):
    code = variant.removeprefix("p.")
    match = re.fullmatch(rf"([{AA}])(\d+)([{AA}])", code)
    if match:
        wt, pos, alt = match.groups()
        i = int(pos) - 1
        if not (0 <= i < len(protein) and protein[i] == wt and wt != alt):
            raise UnmappedPeptide(f"{label}: substitution disagrees with {accession}")
        edited = protein[:i] + alt + protein[i + 1 :]
        for start in _occurrences(edited, peptide):
            if start <= i < start + len(peptide):
                yield ((accession, start + 1, start + len(peptide)),), f"p.{code}"
        return
    match = re.fullmatch(rf"([{AA}])(\d+)(?:_([{AA}])(\d+))?del", code)
    need(
        match, f"{label}: unsupported variant {variant!r}; use p.R123H, p.E746del or p.E746_A750del"
    )
    left, first, right, last = match.groups()
    i, j = int(first) - 1, int(last or first)
    if not (
        0 <= i < j <= len(protein) and protein[i] == left and protein[j - 1] == (right or left)
    ):
        raise UnmappedPeptide(f"{label}: deletion disagrees with {accession}")
    edited = protein[:i] + protein[j:]
    for start in _occurrences(edited, peptide):
        cut = i - start
        if 0 < cut < len(peptide):
            yield _deletion(protein, accession, start, i, j, j + len(peptide) - cut)


def _unannotated_hits(protein, peptide, accession, span):
    offset, end = span or (0, len(protein))
    region = protein[offset:end]
    n = len(peptide)
    found_exact = False
    for start in _occurrences(region, peptide):
        if not span or (start == 0 and n == len(region)):
            yield ((accession, offset + start + 1, offset + start + n),), ""
            found_exact = True
    if found_exact:
        return

    # For a non-exact peptide, every consistent single substitution and every
    # internal deletion is eligible. Alternative boundaries are ambiguous too.
    if not span or len(region) == n:
        for start in range(len(region) - n + 1):
            mismatches = (k for k, aa in enumerate(peptide) if region[start + k] != aa)
            diff = list(islice(mismatches, 2))
            if len(diff) == 1:
                pos = offset + start + diff[0]
                if protein[pos] in AA:
                    variant = f"p.{protein[pos]}{pos + 1}{peptide[diff[0]]}"
                    yield ((accession, offset + start + 1, offset + start + n),), variant
    if len(region) <= n:
        return
    for cut in range(1, n):
        prefix, suffix = peptide[:cut], peptide[cut:]
        if span:
            if region.startswith(prefix) and region.endswith(suffix):
                yield _deletion(protein, accession, offset, offset + cut, end - len(suffix), end)
            continue
        rights = list(_occurrences(region, suffix))
        if rights:
            for left in _occurrences(region, prefix):
                for k in range(bisect_right(rights, left + cut), len(rights)):
                    right = rights[k]
                    yield _deletion(
                        protein, accession, left, left + cut, right, right + len(suffix)
                    )


def _coordinates(parts):
    return "+".join(f"{acc}:{lo}-{hi}" for acc, lo, hi in parts)


def map_peptide(label, seq, source_row, refs):
    """Locate an intact peptide on records loaded with read_human_reference.

    Exact matches take precedence when a variant has not been specified.
    Otherwise consider all single substitutions and all internal deletions.
    Reject multiple compatible mappings, including equivalent deletion placements.
    Two-segment (e.g. fusion) records require both source intervals explicitly.
    """
    need(label and seq and set(seq) <= set(AA), f"{label}: invalid or empty peptide")
    row = dict(source_row)
    need(row.setdefault("id", label) == label, f"{label}: conflicting id in source row")
    acc = row.get("accession")
    if not acc or acc not in refs:
        raise UnmappedPeptide(f"{label}: missing reviewed human reference {acc!r}")
    protein = refs[acc]
    span = _span(row, protein)
    variant = row.get("variant")
    acc2 = row.get("accession2")
    if acc2 or row.get("start2") or row.get("end2"):
        if not acc2 or acc2 not in refs:
            raise UnmappedPeptide(f"{label}: missing second reviewed human reference {acc2!r}")
        span2 = _span(row, refs[acc2], "2")
        need(
            span and span2 and not variant,
            f"{label}: give both segment ranges and an exact two-segment sequence",
        )
        lo, hi = span
        lo2, hi2 = span2
        if protein[lo:hi] + refs[acc2][lo2:hi2] != seq:
            raise UnmappedPeptide(f"{label}: peptide conflicts with the two specified segments")
        return SourceMapping(label, seq, ((acc, lo + 1, hi), (acc2, lo2 + 1, hi2)))
    if variant:
        hits = _variant_hits(protein, seq, acc, variant, label)
        if span:
            hits = (hit for hit in hits if (hit[0][0][1] - 1, hit[0][-1][2]) == span)
    else:
        hits = _unannotated_hits(protein, seq, acc, span)
    matches = list(islice(hits, 2))
    if not matches:
        raise UnmappedPeptide(
            f"{label}: no matching source on {acc}; verify accession/isoform, reference version, coordinates and variant"
        )
    if len(matches) > 1:
        first, second = (_coordinates(parts) for parts, _ in matches)
        raise AmbiguousMapping(
            f"{label}: ambiguous source ({first}, {second}); supply start/end or an explicit variant"
        )
    parts, difference = matches[0]
    return SourceMapping(label, seq, parts, difference)
