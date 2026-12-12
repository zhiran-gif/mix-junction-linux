"""Search complete orders of the supplied targets and audit each retained result."""

from collections import Counter
from itertools import product

CLINICAL = ("GGSGGGGSGG", "RVKR", "GPGPG", "GPSL")
GS = tuple(
    s
    for n in range(1, 11)
    for chars in product("GS", repeat=n)
    for s in ["".join(chars)]
    if all(
        c == "G" or (i >= 2 and s[i - 2 : i] == "GG" and s[i + 1 : i + 3] == "GG")
        for i, c in enumerate(s)
    )
)


def priorities(route, count):
    tiers = Counter(t for t, s in route.joins)
    return (
        -count,
        bool(route.trim),
        *(tiers[t] for t in (5, 4, 3, 2)),
        sum(len(s) for _, s in route.joins),
    )


class Search:
    def __init__(self, ev):
        self.ev = ev
        self.n = len(ev.items)
        self.tested = {}
        self.counts = Counter()

    def eval(self, routes, phase):
        new = list(dict.fromkeys(r for r in routes if r not in self.tested))
        self.ev.prepare(new)
        for r in new:
            self.tested[r] = sum(self.ev.passes(r))
        self.counts[phase] += len(new)

    def key(self, route):
        return priorities(route, self.tested[route])

    def clinical_control(self, r, j, linker):
        return r.change(j, (3 if linker in GS else 4, linker))

    def combo_valid(self, r):
        controls = [
            (j, self.clinical_control(r, j, bridge[:-2]))
            for j, (tier, bridge) in enumerate(r.joins)
            if tier == 5
        ]
        self.ev.prepare([control for _, control in controls])
        for j, control in controls:
            if self.ev.passes(control)[j]:
                return False
        return True

    def valid(self, route):
        return self.combo_valid(route)
