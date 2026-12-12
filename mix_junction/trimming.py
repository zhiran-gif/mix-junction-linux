"""Rule 6. Check one affected II core in the coordinates of the original peptide."""

from .binding import absolute_core, context, source_key
from .inputs import LENGTHS, LIMIT, need


def touched_targets(item, side):
    """Find terminal exposure across all supporting windows, not just the best one."""
    pos = 0 if side == "N" else len(item.seq) - 1
    return tuple(t for t in item.targets if any(a <= pos < b for a, b, _ in t.evidence()))


def _originals(item, touched, scores):
    windows = {w for t in touched for w in t.evidence()}
    keys = {w: source_key(item, "II", w[0], w[1]) for w in windows}
    scores.ensure(keys.values())
    evidence = {}
    for (a, b, allele), key in keys.items():
        rank, offset = scores.data[key][allele]
        core = absolute_core(a, b, offset, allele)
        evidence[a, b, allele] = (core, rank, offset, key)
    return evidence


def trim_target(item, side, scores=None):
    """Select the first affected target only if one independent II core can be retained.

    Without scores this only checks structural constraints. Search passes scores to
    resolve the cores of explicit annotations before admitting a trim.
    """
    need(side in ("N", "C"), "Expected an N or C trim")
    pos = 0 if side == "N" else len(item.seq) - 1
    if pos in item.protected or len(item.seq) - 1 < min(LENGTHS["II"]):
        return None
    touched = touched_targets(item, side)
    if (
        not touched
        or any(t.cls != "II" for t in touched)
        or len({t.label for t in touched}) != len(touched)
    ):
        return None
    cores = {t.core for t in touched if t.core is not None}
    if scores is not None and any(t.core is None for t in touched):
        cores.update(v[0] for v in _originals(item, touched, scores).values())
    if len(cores) > 1 or any(c <= pos < c + 9 for c in cores):
        return None
    return touched[0]


def _retained_windows(item, lo, hi, core, seq, chain_start):
    for n in LENGTHS["II"]:
        for a in range(max(lo, core + 9 - n), min(core, hi - n) + 1):
            b = a + n
            x = chain_start + a - lo
            # The scored fragment must be wholly inside this candidate. Only
            # its model context can contain linkers or neighbouring residues.
            yield a, b, x, ("II", item.seq[a:b], context(seq, x, x + n))


def _best_by_allele(item, lo, hi, core, seq, chain_start, scores):
    windows = list(_retained_windows(item, lo, hi, core, seq, chain_start))
    need(windows, "No supported retained fragment for the original core")
    scores.ensure(key for _, _, _, key in windows)
    best = {}
    for a, b, x, key in windows:
        for allele in scores.panel["II"]:
            rank, offset = scores.data[key][allele]
            if absolute_core(a, b, offset, allele) != core:
                continue
            row = dict(
                allele=allele,
                rank=rank,
                core_start=offset,
                peptide=key[1],
                context=key[2],
                original_range=[a + 1, b],
                chain_range=[x + 1, x + b - a],
            )
            if allele not in best or rank < best[allele]["rank"]:
                best[allele] = row
    return best, len(windows)


def _choose_alleles(original, best):
    # Count a surviving restriction once. Never use an already-retained allele
    # a second time to claim preservation of another original restriction.
    passing = {a for a, row in best.items() if row["rank"] < LIMIT["II"]}
    spare = iter(sorted(passing.difference(original), key=lambda a: (best[a]["rank"], a)))
    return {a: a if a in passing else next(spare, None) for a in original}


def trim_evidence(item, side, lo, hi, seq, chain_start, scores):
    """Return per-target, per-original-allele evidence for a structurally eligible trim."""
    touched = touched_targets(item, side)
    originals = _originals(item, touched, scores)
    cores = {row[0] for row in originals.values()}
    need(len(cores) == 1, "Rule 6 requires exactly one original II core")
    core = next(iter(cores))
    need(lo <= core and core + 9 <= hi, "Original core lost")
    core_peptide = item.seq[core : core + 9]
    best, tested = _best_by_allele(item, lo, hi, core, seq, chain_start, scores)
    alleles = [a for a in scores.panel["II"] if any(a in t.alleles for t in touched)]
    assignment = _choose_alleles(alleles, best)
    removed = 0 if side == "N" else len(item.seq) - 1
    evidence = {}
    for target in touched:
        pairs = []
        for allele in target.alleles:
            # Prefer a directly shortened supporting window for this allele.
            a, b, _ = min(
                (w for w in target.evidence() if w[2] == allele),
                key=lambda w: (not (w[0] <= removed < w[1]), originals[w][1], w),
            )
            _, rank, offset, key = originals[a, b, allele]
            chosen = assignment[allele]
            final = best.get(chosen)
            prior = best.get(allele)
            pair = dict(
                allele=allele,
                final_allele=chosen,
                hla_changed=bool(chosen and chosen != allele),
                passed=bool(chosen),
                original_rank=rank,
                original_passed=rank < LIMIT["II"],
                original_peptide=key[1],
                original_context=key[2],
                original_range=[a + 1, b],
                original_core=core_peptide,
                original_core_start=offset,
                core_original_range=[core + 1, core + 9],
                core_chain_range=[chain_start + core - lo + 1, chain_start + core - lo + 9],
                supported_windows_tested=tested,
                original_allele_best_same_core=prior,
                original_allele_status=(
                    "no_same_position_core"
                    if not prior
                    else "below_threshold"
                    if prior["rank"] < LIMIT["II"]
                    else "rank_not_below_threshold"
                ),
                final_rank=final["rank"] if final else None,
                final_peptide=final["peptide"] if final else None,
                final_context=final["context"] if final else None,
                final_core=core_peptide if final else None,
                final_core_start=final["core_start"] if final else None,
                final_original_range=final["original_range"] if final else None,
                final_chain_range=final["chain_range"] if final else None,
            )
            pairs.append(pair)
        evidence[target.label] = dict(
            status="trim-retained" if all(p["passed"] for p in pairs) else "rejected",
            end_removed=side,
            removed_residue=item.seq[removed],
            original_position_removed=removed + 1,
            pairs=pairs,
        )
    return evidence
