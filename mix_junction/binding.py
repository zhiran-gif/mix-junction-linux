"""Discover predicted targets on each intact candidate, before ordering."""

import csv
from collections import defaultdict
from dataclasses import replace

from .inputs import AUTO, LENGTHS, LIMIT, Target, need


def context(seq, start, end):
    return (
        seq[max(0, start - 3) : start].rjust(3, "-")
        + seq[start : start + 3]
        + seq[end - 3 : end]
        + seq[end : end + 3].ljust(3, "-")
    )


def source_key(item, cls, start, end):
    c = ""
    if cls == "II":
        left = len(item.n)
        c = context(item.n + item.seq + item.c, left + start, left + end)
    return cls, item.seq[start:end], c


def absolute_core(start, end, offset, allele):
    """Mix's CoreP1 is one-based within a window. Return a candidate-relative offset."""
    need(
        type(offset) is int and 1 <= offset <= end - start - 8,
        f"Missing or invalid CoreP1 for {allele} at {start + 1}-{end}",
    )
    return start + offset - 1


def _spans(item, start, end):
    return all(start <= p < end for p in item.protected) if item.protected else None


def _windows(item, panel):
    for cls, lengths in LENGTHS.items():
        if panel[cls]:
            for n in lengths:
                for start in range(len(item.seq) - n + 1):
                    yield start, start + n, source_key(item, cls, start, start + n)


def _scan(item, scores, writer):
    groups = defaultdict(list)
    counts = dict(scored_I=0, scored_II=0, hits_I=0, hits_II=0, targets_I=0, targets_II=0)
    spanning = core_spanning = 0
    for start, end, key in _windows(item, scores.panel):
        cls, peptide, c = key
        for allele in scores.panel[cls]:
            rank, offset = scores.data[key][allele]
            core = absolute_core(start, end, offset, allele) if cls == "II" else None
            spans = _spans(item, start, end)
            core_spans = _spans(item, core, core + 9) if core is not None else None
            counts["scored_" + cls] += 1
            label = ""
            if rank < LIMIT[cls]:
                counts["hits_" + cls] += 1
                spanning += int(bool(spans))
                core_spanning += int(bool(core_spans))
                # An I interval or a II core at one physical position is a single
                # target even if many windows and/or alleles support it.
                label = f"I-{start + 1}-{end}" if cls == "I" else f"II-core-{core + 1}-{core + 9}"
                groups[cls, label, core].append((rank, start, end, allele))
            core_fields = (
                (offset, core + 1, core + 9, item.seq[core : core + 9])
                if core is not None
                else ("", "", "", "")
            )
            writer.writerow(
                (
                    item.label,
                    item.source,
                    cls,
                    start + 1,
                    end,
                    peptide,
                    c,
                    allele,
                    rank,
                    LIMIT[cls],
                    int(bool(label)),
                    label,
                    *core_fields,
                    spans,
                    core_spans,
                )
            )
    targets = []
    for (cls, label, core), evidence in groups.items():
        counts["targets_" + cls] += 1
        evidence.sort()
        windows = tuple((a, b, allele) for _, a, b, allele in evidence)
        alleles = tuple(a for a in scores.panel[cls] if any(w[2] == a for w in windows))
        _, start, end, _ = evidence[0]
        targets.append(Target(label, cls, start, end, alleles, core, windows))
    if not counts["scored_I"] and not counts["scored_II"]:
        status = "no_supported_window"
    elif not targets:
        status = "no_hit"
    elif item.protected and not spanning:
        status = "hit_without_variant"
    else:
        status = "hit_spans_variant" if item.protected else "hit_no_variant"
    summary = dict(
        id=item.label,
        mapping=item.source,
        status=status,
        protected_positions=[p + 1 for p in sorted(item.protected)],
        **counts,
        hits_spanning_variant=spanning if item.protected else None,
        II_hits_core_spanning_variant=core_spanning if item.protected else None,
    )
    return replace(item, targets=tuple(targets)), summary


def discover(items, scores, folder):
    """Demand complete evidence before interpreting any non-hit as negative."""
    keys = {key for item in items for _, _, key in _windows(item, scores.panel)}
    scores.ensure(keys)
    results, summaries = [], []
    with (folder / "original_windows.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "id mapping class start end peptide context allele percent_rank threshold "
                "hit target core_p1 core_start core_end core spans_variant core_spans_variant"
            ).split()
        )
        for item in items:
            updated, summary = _scan(item, scores, writer)
            results.append(updated)
            summaries.append(summary)
    with (folder / "original_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, summaries[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)
    totals = {
        f"{metric}_{cls}": sum(row[f"{metric}_{cls}"] for row in summaries)
        for metric in ("scored", "hits", "targets")
        for cls in LENGTHS
    }
    with_hits = sum(bool(item.targets) for item in results)
    return results, dict(
        mode=AUTO,
        unique_queries=len(keys),
        **totals,
        candidates_with_hits=with_hits,
        candidates_without_hits=len(items) - with_hits,
        candidates=summaries,
    )
