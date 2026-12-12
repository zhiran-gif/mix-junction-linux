"""Render a self-contained, offline A/B report from the verified output files."""

import csv
import json
import os
import tempfile

from .plans import load_preview, verified_original
from .run_batch import HERE, require


def route_view(folder, route):
    name = route["name"]
    with (folder / "junctions.tsv").open() as rows:
        joins = [
            dict(
                n=int(r["junction"]),
                left=r["left"],
                right=r["right"],
                i=r["min_I"] or None,
                ii=r["min_II"] or None,
                I=int(r["alerts_I"]),
                II=int(r["alerts_II"]),
                **{"pass": r["passed"] == "1"},
            )
            for r in csv.DictReader(rows, delimiter="\t")
            if r["route"] == name
        ]
    require(
        len(joins) == route["total"] == len(route["order"]) - 1
        and all(
            j["n"] == i + 1
            and [j["left"], j["right"]] == route["order"][i : i + 2]
            and j["pass"] == (j["I"] + j["II"] == 0)
            for i, j in enumerate(joins)
        )
        and [j["n"] for j in joins if not j["pass"]] == route["alerts"]
        and sum(j["pass"] for j in joins) == route["passed"],
        "接头明细与整链不匹配。",
    )
    return {
        **{k: route[k] for k in ["name", "passed", "total", "alerts", "trim", "sequence"]},
        "junctions": joins,
    }


def explanation(original):
    proof = next((s for s in original.get("rule_stages", []) if s.get("no_outgoing")), {})
    names = proof.get("no_outgoing", [])
    route = original["routes"][0]
    if len(names) < 2 or proof["upper_bound"] != route["passed"]:
        return ""
    return f"{'、'.join(names)} 的后面接其他候选都会触发预测报警。一条链只有一个末尾位置，保留原长最多可通过 {route['passed']}/{route['total']} 个接头。"


def render(folder):
    config, original = verified_original(folder)
    result = load_preview(folder, config)
    data = dict(
        title=config.get("title") or "人源肿瘤候选",
        backend=original.get("source", {}).get("method", "path"),
        id=config["result_sha256"][:12],
        size=original["candidates"],
        reason=explanation(original),
        routes=[route_view(folder, r) for r in original["routes"]],
        review=None,
    )
    if result:
        data["review"] = dict(status=result["status"], attempts=result["attempts"])
        if result["status"] == "available":
            data["review"].update(
                {k: result[k] for k in ["evidence", "original_candidate", "original_length"]}
            )
            data["review"]["route"] = route_view(folder / "preview", result["route"])
    template = (HERE / "plans.html").read_text()
    payload = (
        json.dumps(data, ensure_ascii=False, allow_nan=False)
        .replace("<", r"\u003c")
        .replace(">", r"\u003e")
        .replace("&", r"\u0026")
    )
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=folder, delete=False) as tmp:
        tmp.write(template.replace("__PAYLOAD__", payload))
    os.replace(tmp.name, folder / "report.html")
