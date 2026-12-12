"""Evaluate junctions and protected targets in their actual chain coordinates."""

from dataclasses import dataclass
from functools import lru_cache

from .binding import context
from .inputs import LENGTHS, LIMIT, need
from .trimming import trim_evidence, trim_target

DIRECT = (1, "")


@dataclass(frozen=True)
class Route:
    order: tuple
    joins: tuple
    trim: tuple = ()

    def change(self, j, option):
        return Route(self.order, self.joins[:j] + (option,) + self.joins[j + 1 :], self.trim)


def bounds(item, i, trim):
    return int(trim == (i, "N")), len(item.seq) - int(trim == (i, "C"))


class Evaluation:
    def __init__(self, items, scores):
        self.items = items
        self.scores = scores
        self.native = set()
        for item in items:
            source = item.n + item.seq + item.c
            self.native.update(
                source[i : i + n] for n in range(8, 20) for i in range(len(source) - n + 1)
            )
        self.windows = lru_cache(maxsize=4096)(self._windows)
        self.status = lru_cache(maxsize=16384)(self._status)

    def build(self, route):
        chain = ""
        starts, edges = [], []
        for j, i in enumerate(route.order):
            item = self.items[i]
            start, end = bounds(item, i, route.trim)
            starts.append(len(chain))
            chain += item.seq[start:end]
            if j < len(route.joins):
                a = len(chain)
                chain += route.joins[j][1]
                edges.append((a, len(chain)))
        return chain, starts, edges

    def _windows(self, left, bridge, right):
        # Up to 18 residues of window plus 3 of context on either side.
        seq = left + bridge + right
        a, b = len(left), len(left) + len(bridge)
        rows = []
        for cls, alleles in self.scores.panel.items():
            if not alleles:
                continue
            for n in LENGTHS[cls]:
                for x in range(max(0, a - n + 1), min(b, len(seq) - n + 1)):
                    p = seq[x : x + n]
                    c = context(seq, x, x + n) if cls == "II" else ""
                    rows.append((x - a, (cls, p, c), p in self.native))
        return rows

    def slices(self, route):
        seq, _, edges = self.build(route)
        return [(seq[max(0, a - 21) : a], seq[a:b], seq[b : b + 21]) for a, b in edges]

    def prepare(self, routes):
        edges = {e for r in routes for e in self.slices(r)}
        self.scores.ensure(
            {key for e in edges for _, key, native in self.windows(*e) if not native}
        )

    def _status(self, edge):
        return not any(
            rank < LIMIT[key[0]]
            for _, key, native in self.windows(*edge)
            if not native
            for rank, _ in self.scores.data[key].values()
        )

    def passes(self, route):
        return [self.status(edge) for edge in self.slices(route)]

    def evidence(self, route, j):
        seq, _, edges = self.build(route)
        a, b = edges[j]
        left = seq[max(0, a - 21) : a]
        for offset, key, native in self.windows(left, seq[a:b], seq[b : b + 21]):
            cls, p, c = key
            start = a + offset
            if native:
                yield (start + 1, start + len(p), cls, p, c, "", None, "native")
            else:
                for allele, (rank, _) in self.scores.data[key].items():
                    yield (
                        start + 1,
                        start + len(p),
                        cls,
                        p,
                        c,
                        allele,
                        rank,
                        "alert" if rank < LIMIT[cls] else "pass",
                    )

    def retention(self, route):
        seq, starts, _ = self.build(route)
        records = []
        for i, chain_start in zip(route.order, starts):
            item = self.items[i]
            lo, hi = bounds(item, i, route.trim)
            affected = {}
            if route.trim and route.trim[0] == i:
                side = route.trim[1]
                need(trim_target(item, side, self.scores), "Ineligible trim")
                affected = trim_evidence(item, side, lo, hi, seq, chain_start, self.scores)
            for t in item.targets:
                a = chain_start + max(t.start, lo) - lo
                b = chain_start + min(t.end, hi) - lo
                original, actual = item.seq[t.start : t.end], seq[a:b]
                rec = dict(
                    candidate=item.label,
                    target=t.label,
                    hla=t.alleles,
                    original=original,
                    retained=actual,
                    original_range=[t.start + 1, t.end],
                    chain_range=[a + 1, b],
                    mapping=item.source,
                    protected_residues=[
                        dict(
                            original_position=p + 1,
                            chain_position=chain_start + p - lo + 1,
                            original=item.seq[p],
                            retained=seq[chain_start + p - lo],
                        )
                        for p in sorted(item.protected)
                        if t.start <= p < t.end
                    ],
                )
                if t.windows:
                    rec.update(predicted=True, supporting_allele_windows=len(t.windows))
                    if t.core is not None:
                        rec.update(
                            core=item.seq[t.core : t.core + 9],
                            core_original_range=[t.core + 1, t.core + 9],
                            core_chain_range=[
                                chain_start + t.core - lo + 1,
                                chain_start + t.core - lo + 9,
                            ],
                        )
                if t.label in affected:
                    rec.update(affected[t.label])
                else:
                    need(original == actual, "Unexpected change to target")
                    rec["status"] = "intact"
                records.append(rec)
        return records
