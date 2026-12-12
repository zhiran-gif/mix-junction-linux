"""Assemble intact candidates from the project's existing five junction rules."""

from collections import defaultdict
from itertools import permutations
from random import Random

from .chain import DIRECT, Route
from .search import CLINICAL, GS


def solve_path(cost):
    """Assignment with subtour elimination. Node zero joins the two path ends."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix

    size = len(cost)
    a, b = np.where(~np.eye(size, dtype=bool))
    index = np.arange(len(a))
    rows = [*a, *(size + b)]
    cols = [*index, *index]
    lower = [1.0] * (2 * size)
    upper = lower.copy()
    for _ in range(100):
        matrix = coo_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(lower), len(a))).tocsr()
        result = milp(
            np.asarray(cost)[a, b],
            integrality=np.ones(len(a)),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(matrix, lower, upper),
            options={"time_limit": 12, "mip_rel_gap": 0.0},
        )
        if result.x is None:
            return None
        selected = result.x > 0.5
        nxt = dict(zip(a[selected], b[selected]))
        if len(nxt) != size or len(set(nxt.values())) != size:
            return None
        unseen = set(nxt)
        cycles = []
        while unseen:
            node = min(unseen)
            cycle = []
            while node in unseen:
                unseen.remove(node)
                cycle.append(node)
                node = nxt[node]
            cycles.append(cycle)
        if len(cycles) == 1:
            return tuple(int(node - 1) for node in cycles[0][1:])
        for cycle in cycles:
            inside = index[np.isin(a, cycle) & np.isin(b, cycle)]
            rows.extend([len(lower)] * len(inside))
            cols.extend(inside)
            lower.append(-np.inf)
            upper.append(len(cycle) - 1)
    return None


def five_rules(search, settings):
    ev = search.ev
    size = search.n
    if size == 1:
        route = Route((0,), ())
        search.eval([route], "direct")
        return [route], []
    pairs = list(permutations(range(size), 2))
    options = defaultdict(list)
    observed = {}
    local_pass = set()
    log = []

    def screen(trials, tier):
        """Screen in pairs to shortlist. Only full-chain results count for acceptance."""
        pending = [(a, b, link) for a, b, link in trials if (a, b, link) not in observed]
        block = 192
        for start in range(0, len(pending), block):
            group = pending[start : start + block]
            local = [Route((a, b), ((tier, link),)) for a, b, link in group]
            ev.prepare(local)
            for (a, b, link), route in zip(group, local):
                edge = ev.slices(route)[0]
                ok = ev.passes(route)[0]
                if ok:
                    local_pass.add((a, b, link))
                # End padding can change in a complete chain. An alert confined to
                # the supplied pair is independent of other neighbours.
                if not ok and (len(ev.items[a].seq) < 21 or len(ev.items[b].seq) < 21):
                    seq = ev.items[a].seq + link + ev.items[b].seq
                    boundary = len(ev.items[a].seq)
                    # _windows reports signed offsets from the left edge.
                    ok = not any(
                        key in ev.scores.alert_keys
                        and (
                            key[0] == "I"
                            or (
                                boundary + offset >= 3
                                and boundary + offset + len(key[1]) + 3 <= len(seq)
                            )
                        )
                        for offset, key, native in ev.windows(*edge)
                        if not native
                    )
                observed[a, b, link] = ok
                if ok:
                    options[a, b].append((tier, link))

    def propose(tier):
        tried = set()
        best_before = max(search.tested.values(), default=0)
        for attempt in range(settings["path_trials"]):
            rng = Random(settings["seed"] + attempt)
            cost = [[0] * (size + 1) for _ in range(size + 1)]
            joins = {}
            for a, b in pairs:
                choices = options.get((a, b), [])
                if choices:
                    value, pick = min(
                        (1000 * (t - 1) + 10 * len(link) + rng.randrange(380), (t, link))
                        for t, link in choices
                    )
                else:
                    value, pick = 500000 + rng.randrange(500), DIRECT
                cost[a + 1][b + 1] = value
                joins[a, b] = pick
            order = solve_path(cost)
            if order is None:
                continue
            route = Route(order, tuple(joins[p] for p in zip(order, order[1:])))
            if route in tried:
                continue
            tried.add(route)
            search.eval([route], f"path_rule_{tier}")
            if search.tested[route] == size - 1 and search.valid(route):
                break
        eligible = [r for r in search.tested if search.valid(r)]
        high = max((search.tested[r] for r in eligible), default=best_before)
        log.append(dict(rule=tier, screened_options=len(observed), paths=len(tried), best=high))
        print(f"Rule {tier}: {high}/{size - 1}", flush=True)
        return high == size - 1

    # Include the original ranking as a baseline. Retain every full-chain
    # candidate, including previous stages, when selecting the final best.
    search.eval([Route(tuple(range(size)), (DIRECT,) * (size - 1))], "original")
    if search.tested[next(iter(search.tested))] < size - 1:
        for tier in range(1, 6):
            if tier == 1:
                work = [(a, b, "") for a, b in pairs]
            elif tier == 2:
                work = [
                    (a, b, flank[-k:])
                    for a, b in pairs
                    if not options.get((a, b))
                    for flank in [ev.items[b].n.rsplit("X", 1)[-1]]
                    for k in range(1, len(flank) + 1)
                ]
            else:
                if tier == 3:
                    incoming = {
                        b: sum(bool(options.get((a, b))) for a in range(size)) for b in range(size)
                    }
                    outgoing = {
                        a: sum(bool(options.get((a, b))) for b in range(size)) for a in range(size)
                    }
                    limited = [
                        (a, b)
                        for a, b in pairs
                        if outgoing[a] < settings["degree_focus"]
                        or incoming[b] < settings["degree_focus"]
                    ]
                missing = [(a, b) for a, b in limited if not options.get((a, b))]
                if tier in (3, 4):
                    links = GS if tier == 3 else CLINICAL
                    work = [(a, b, link) for a, b in missing for link in links]
                else:
                    # A passing or context-dependent stand-alone linker may still
                    # fail in a complete chain. Check rule 5 there unconditionally.
                    work = [
                        (a, b, link + flank[-2:])
                        for a, b in missing
                        for flank in [ev.items[b].n.rsplit("X", 1)[-1]]
                        if len(flank) >= 2
                        for link in CLINICAL
                    ]
            screen(work, tier)
            if propose(tier):
                break
    # Pair scores can change in the complete assembly. Use validation feedback
    # only from this run, and retain the best eligible path across all attempts.
    eligible = [r for r in search.tested if search.valid(r)]
    leader = min(eligible, key=search.key)
    if search.tested[leader] < size - 1:

        def history(route, good, bad):
            flags = ev.passes(route)
            for j, (a, b) in enumerate(zip(route.order, route.order[1:])):
                t, link = route.joins[j]
                allowed = t != 5 or not standalone_passes(route, j, link)
                (good if flags[j] and allowed else bad)[a, b, link] += 1

        def standalone_passes(route, j, link):
            control = search.clinical_control(route, j, link[:-2])
            ev.prepare([control])
            return ev.passes(control)[j]

        good, bad = defaultdict(int), defaultdict(int)
        for route in search.tested:
            history(route, good, bad)

        # A certified lack of outgoing edges limits the attainable number:
        # only one such candidate can occupy the last position. Each missing
        # option must have been explicitly screened with a stable rejection.
        def exhausted(a):
            for b in range(size):
                if a == b:
                    continue
                flank = ev.items[b].n.rsplit("X", 1)[-1]
                links = {"", *GS, *CLINICAL, *(flank[-k:] for k in range(1, len(flank) + 1))}
                if len(flank) >= 2:
                    links.update(s + flank[-2:] for s in CLINICAL)
                if any(observed.get((a, b, link)) is not False for link in links):
                    return False
            return True

        blocked = [a for a in range(size) if exhausted(a)]
        upper = size - 1 - max(0, len(blocked) - 1)
        if search.tested[leader] < upper:
            failed = [j for j, passed in enumerate(ev.passes(leader)) if not passed]
            critical = {i for j in failed for i in leader.order[j : j + 2]}
            focus = [(a, b) for a, b in pairs if a in critical or b in critical]
            for tier in range(2, 6):
                candidates = []
                for a, b in focus:
                    if any(good[a, b, s] > bad[a, b, s] for _, s in options.get((a, b), [])):
                        continue
                    flank = ev.items[b].n.rsplit("X", 1)[-1]
                    if tier == 2:
                        links = [flank[-k:] for k in range(1, len(flank) + 1)]
                    elif tier == 3:
                        links = GS
                    elif tier == 4:
                        links = CLINICAL
                    else:
                        links = [s + flank[-2:] for s in CLINICAL] if len(flank) >= 2 else []
                    candidates.extend((a, b, link) for link in links)
                screen(candidates, tier)

            seen = set(search.tested)
            for attempt in range(settings["validation_trials"]):
                rng = Random(settings["seed"] + 1009 + attempt)
                joins = {}
                cost = [[0] * (size + 1) for _ in range(size + 1)]
                for a, b in pairs:
                    choices = options.get((a, b), [])
                    if choices:
                        ranked = []
                        for t, link in choices:
                            k = a, b, link
                            # A result in a real full chain is stronger evidence
                            # than a provisional result on an isolated pair.
                            pos, neg = good[k], bad[k]
                            weight = 60 if k in local_pass else 3500
                            if pos or neg:
                                weight = 18000 * neg / (pos + neg)
                            value = int(weight) + (t - 1) * 65 + len(link) * 3 + rng.randrange(520)
                            ranked.append((value, (t, link)))
                        value, pick = min(ranked)
                    else:
                        value, pick = 500000 + rng.randrange(3000), DIRECT
                    cost[a + 1][b + 1] = value
                    joins[a, b] = pick
                order = solve_path(cost)
                if order is None:
                    continue
                route = Route(order, tuple(joins[p] for p in zip(order, order[1:])))
                if route in seen:
                    continue
                seen.add(route)
                search.eval([route], "full_chain_feedback")
                history(route, good, bad)
                if search.tested[route] == upper and search.valid(route):
                    break
        high = max(search.tested[r] for r in search.tested if search.valid(r))
        log.append(
            dict(
                rule="whole_chain_recheck",
                best=high,
                upper_bound=upper,
                no_outgoing=[ev.items[a].label for a in blocked],
            )
        )
        print(f"Full-chain recheck: {high}/{size - 1}, upper bound {upper}", flush=True)
    eligible = [route for route in search.tested if search.valid(route)]
    best = min(search.key(route) for route in eligible)
    return [route for route in eligible if search.key(route) == best], log
