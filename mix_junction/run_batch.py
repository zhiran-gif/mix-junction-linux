"""Original Mix scoring and whole-chain audit shared by both plans."""

import hashlib
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROTOCOL = json.loads((HERE / "protocol.json").read_text())
MODELS = PROTOCOL["models"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def save(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def components():
    from .chain import Evaluation
    from .inputs import LIMIT
    from .scoring import Scores
    from .search import Search

    class LocalScores(Scores):
        def __init__(self, panel, image, pool):
            super().__init__(panel, image=image)
            self.pool = pool
            self.alert_keys = set()
            self.last_progress = time.monotonic()

        def evaluate_chunk(self, task):
            cls, queries = task
            worker = Scores(self.panel, image=self.image)
            worker._predict(cls, queries)
            require(worker.meta["models"][cls] == MODELS[cls], f"Unexpected model for {cls}")
            return cls, worker.data

        def ensure(self, keys):
            fresh = set(keys).difference(self.data)
            tasks = []
            for cls in self.panel:
                queries = sorted((pep, ctx) for c, pep, ctx in fresh if c == cls)
                tasks.extend((cls, queries[i : i + 600]) for i in range(0, len(queries), 600))
            for cls, batch in self.pool.map(self.evaluate_chunk, tasks):
                self.model(cls, MODELS[cls])
                self.alert_keys.update(
                    k for k, vals in batch.items() if any(v[0] < LIMIT[cls] for v in vals.values())
                )
                self.data.update(batch)
            if time.monotonic() - self.last_progress >= 75:
                print(f"{len(self.data)} live model queries", flush=True)
                self.last_progress = time.monotonic()

    class Screen(Evaluation):
        """A single real below-threshold window proves rejection. Passing edges are fully scored."""

        def __init__(self, items, scores):
            super().__init__(items, scores)
            self.edge_pass = {}

        def prepare(self, routes):
            edges = {e for route in routes for e in self.slices(route)}.difference(self.edge_pass)
            pending = {}
            for edge in edges:
                keys = {key for _, key, native in self.windows(*edge) if not native}
                if not keys.isdisjoint(self.scores.alert_keys):
                    self.edge_pass[edge] = False
                    continue
                fresh = keys.difference(self.scores.data)
                if fresh:
                    # Order affects work only. The existential alert rule has no margin approximation.
                    pending[edge] = sorted(
                        fresh, key=lambda k: (abs(len(k[1]) - (9 if k[0] == "I" else 15)), k)
                    )
                else:
                    self.edge_pass[edge] = True
            start = 0
            stops = [24, 72, None] if len(pending) > 12 else [None]
            for stop in stops:
                if not pending:
                    break
                self.scores.ensure(key for keys in pending.values() for key in keys[start:stop])
                for edge, keys in list(pending.items()):
                    if any(k in self.scores.alert_keys for k in keys[start:stop]):
                        self.edge_pass[edge] = False
                        del pending[edge]
                    elif stop is None or len(keys) <= stop:
                        self.edge_pass[edge] = True
                        del pending[edge]
                start = stop
            require(not pending, "Incomplete junction decision")

        def _status(self, edge):
            return self.edge_pass[edge]

        def evidence(self, route, j):
            edge = self.slices(route)[j]
            self.scores.ensure(k for _, k, native in self.windows(*edge) if not native)
            yield from super().evidence(route, j)

    return LocalScores, Screen, Search


def evaluate_output(ev, route, name, windows, compact):
    from .chain import bounds
    from .trimming import trim_target

    ev.prepare([route])
    flags = list(ev.passes(route))
    sequence, starts, _ = ev.build(route)
    fingerprint = hashlib.sha256(sequence.encode()).hexdigest()
    disallowed = []
    controls = []
    for j, ((tier, link), ok) in enumerate(zip(route.joins, flags)):
        legal = tier != 0
        if tier == 5:
            control = route.change(j, (4, link[:-2]))
            ev.prepare([control])
            legal = not ev.passes(control)[j]
            controls.append({"junction": j + 1, "single_linker_alert": legal})
        if not legal:
            disallowed.append(j + 1)
        minima = {}
        counts = {"I": 0, "II": 0}
        for record in ev.evidence(route, j):
            start, end, cls, pep, ctx, allele, rank, decision = record
            windows.writerow([name, j + 1, *record])
            if rank is not None:
                minima[cls] = min(minima.get(cls, 101), rank)
                counts[cls] += decision == "alert"
        require(ok == (sum(counts.values()) == 0), "Junction/window decisions disagree")
        ranks = [minima.get(c) for c in ("I", "II")]
        compact.writerow(
            [
                name,
                j + 1,
                ev.items[route.order[j]].label,
                ev.items[route.order[j + 1]].label,
                link,
                tier,
                int(legal),
                int(ok),
                *ranks,
                counts["I"],
                counts["II"],
            ]
        )
    eligible = True
    retention = []
    if route.trim:
        i, side = route.trim
        eligible = bool(trim_target(ev.items[i], side, ev.scores))
        if eligible:
            retention = [r for r in ev.retention(route) if r["status"] != "intact"]
            eligible = (
                bool(retention) and all(r["status"] != "rejected" for r in retention) and all(flags)
            )
    order = [ev.items[i].label for i in route.order]
    for i, start in zip(route.order, starts):
        item = ev.items[i]
        lo, hi = bounds(item, i, route.trim)
        require(
            sequence[start : start + hi - lo] == item.seq[lo:hi],
            "Candidate reconstruction mismatch",
        )
        require(all(lo <= p < hi for p in item.protected), "A protected residue was lost")
    report = dict(
        name=name,
        order=order,
        bridges=[b for _, b in route.joins],
        trim=[ev.items[route.trim[0]].label, route.trim[1]] if route.trim else [],
        sequence=sequence,
        sequence_sha256=fingerprint,
        passed=sum(flags),
        total=len(flags),
        alerts=[j + 1 for j, v in enumerate(flags) if not v],
        inadmissible_junctions=disallowed,
        rule5_controls=controls,
        trim_eligible=eligible,
        trim_evidence=retention,
        both_passed=sum(ok and j + 1 not in disallowed for j, ok in enumerate(flags)),
        whole_route_admissible=not disallowed and eligible,
    )
    return report
