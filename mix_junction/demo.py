"""Offline UI fixture. There is no scoring backend or biological input."""

from .plan_view import write_page


def render_demo(folder, lang="zh"):
    parts = {"Sample-1": "1" * 22, "Sample-2": "2" * 21, "Sample-3": "3" * 25}

    def route(name, order, gaps, alerts, trim=None):
        joins = [
            {"n": n, "left": left, "right": right, "pass": n not in alerts}
            for n, (left, right) in enumerate(zip(order, order[1:]), 1)
        ]
        symbols = dict(parts)
        if trim:
            symbols[trim[0]] = symbols[trim[0]][:-1]
        seq = symbols[order[0]]
        for size, key in zip(gaps, order[1:], strict=True):
            seq += "-" * size + symbols[key]
        return dict(
            name=name,
            total=len(joins),
            passed=len(joins) - len(alerts),
            alerts=alerts,
            trim=trim,
            sequence=seq,
            junctions=joins,
        )

    one, two, three = parts
    a = route("R1", [one, three, two], [1, 0], [2])
    b = route("B", [two, three, one], [6, 7], [], [three, "C"])
    data = dict(
        demo=True,
        lang=lang,
        id="UI-DEMO",
        size=len(parts),
        routes=[a],
        review=dict(
            status="available",
            attempts=[],
            route=b,
            original_candidate=parts[three],
            original_length=len(parts[three]),
        ),
    )
    folder.mkdir(parents=True, exist_ok=False)
    write_page(folder, data)
