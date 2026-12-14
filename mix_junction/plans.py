"""Publish A immediately. Only an explicit preview request can evaluate B."""

import fcntl
import hashlib
import json
import os
import tempfile
from dataclasses import replace
from pathlib import Path

from . import __version__
from .run_batch import HERE, PROTOCOL, digest, require, save
from .runtime import evaluated_input, fasta_record, paths, write_route


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verified_original(folder):
    config = read(folder / "review.json")
    original = read(folder / "result.json")
    require(
        config["result_sha256"] == digest(folder / "result.json")
        and config["junctions_sha256"] == digest(folder / "junctions.tsv"),
        "原长结果文件有变化，请核对。",
    )
    require(
        original["mode"] == "search"
        and original["active_rules"] == [1, 2, 3, 4, 5]
        and original["routes"]
        and not original["rule6"]["executed"],
        "需要前五条的原长结果。",
    )
    for r in original["routes"]:
        require(
            not r["trim"]
            and r["whole_route_admissible"]
            and r["sequence_sha256"] == hashlib.sha256(r["sequence"].encode()).hexdigest(),
            "原长方案校验失败。",
        )
    return config, original


def load_preview(folder, config):
    path = folder / "preview/result.json"
    if not path.is_file():
        return None
    result = read(path)
    require(result["parent_sha256"] == config["result_sha256"], "备选方案与原长结果不匹配。")
    require(result["status"] in {"available", "none_found", "ineligible"}, "无法识别评估状态。")
    if result["status"] == "available":
        route = result["route"]
        require(
            route["whole_route_admissible"]
            and route["trim_eligible"]
            and route["trim"]
            and route["passed"] == route["total"]
            and not route["alerts"]
            and result["evidence"]
            and all(p["passed"] and p["same_core"] for p in result["evidence"])
            and route["sequence_sha256"] == hashlib.sha256(route["sequence"].encode()).hexdigest()
            and digest(path.parent / "junctions.tsv") == result["junctions_sha256"],
            "备选方案的复核证据不完整。",
        )
    return result


def verify_target(ev, route, records):
    """Require direct shortened-window support on each original allele, in final context."""
    from .binding import absolute_core, context
    from .inputs import LENGTHS, LIMIT

    seq, starts, _ = ev.build(route)
    index, side = route.trim
    origin = starts[route.order.index(index)]
    pairs = []
    for target in records:
        for pair in target["pairs"]:
            start, end = pair["original_range"]
            removed = target["original_position_removed"]
            a, b = start - 1, end
            if start <= removed <= end:
                if side == "N":
                    a += 1
                else:
                    b -= 1
            left = origin + a - int(side == "N")
            right = left + b - a
            if b - a not in LENGTHS["II"]:
                return []
            key = ("II", seq[left:right], context(seq, left, right))
            require(key[1] == ev.items[index].seq[a:b], "目标坐标复核失败。")
            ev.scores.ensure([key])
            rank, offset = ev.scores.data[key][pair["allele"]]
            match = (
                absolute_core(a, b, offset, pair["allele"]) + 1 == pair["core_original_range"][0]
            )
            pairs.append(
                dict(
                    allele=pair["allele"],
                    original=pair["original_peptide"],
                    retained=key[1],
                    original_rank=pair["original_rank"],
                    rank=rank,
                    core=pair["original_core"],
                    same_core=match,
                    context=key[2],
                    passed=match and rank < LIMIT["II"] and pair["original_passed"],
                )
            )
    return pairs


def assess(folder, original, items, scores, Screen, Search):
    from .chain import Evaluation, Route
    from .intact_search import five_rules
    from .trimming import trim_target

    dense = Evaluation(items, scores)
    cfg = PROTOCOL["search"]
    limited = {name for stage in original["rule_stages"] for name in stage.get("no_outgoing", [])}
    adjacent = {
        name for r in original["routes"] for j in r["alerts"] for name in r["order"][j - 1 : j + 1]
    }
    choices = [
        (i, side)
        for i, item in enumerate(items)
        for side in ("N", "C")
        if trim_target(item, side, scores)
    ]
    choices.sort(
        key=lambda v: (
            items[v[0]].label not in limited,
            items[v[0]].label not in adjacent,
            items[v[0]].label,
            v[1],
        )
    )

    class TargetCheckedSearch(Search):
        """Keep the target evidence for this preview separate from every other trial."""

        def __init__(self, screen, trim):
            super().__init__(screen)
            self.trim = trim
            self.evaluations = {}

        def valid(self, proposed):
            if not super().valid(proposed):
                return False
            if self.tested[proposed] < len(items) - 1:
                return True
            if proposed not in self.evaluations:
                route = Route(proposed.order, proposed.joins, self.trim)
                affected = [r for r in dense.retention(route) if r["status"] != "intact"]
                evidence = []
                if affected and all(r["status"] == "trim-retained" for r in affected):
                    evidence = verify_target(dense, route, affected)
                self.evaluations[proposed] = evidence
            evidence = self.evaluations[proposed]
            return bool(evidence) and all(p["passed"] for p in evidence)

    attempts = []
    for index, side in choices:
        item = items[index]
        trial = dict(candidate=item.label, side=side)
        attempts.append(trial)
        print("Checking alternative", len(attempts), "of", len(choices), flush=True)
        # Supply the existing five-rule search with an isolated view. Source
        # background and final protected coordinates always come from the originals.
        view = list(items)
        view[index] = replace(
            item,
            seq=item.seq[1:] if side == "N" else item.seq[:-1],
            n=(item.n + item.seq[0])[-3:] if side == "N" else item.n,
        )
        screen = Screen(view, scores)
        screen.native = dense.native
        search = TargetCheckedSearch(screen, (index, side))
        evaluations = search.evaluations
        # The existing search accepts a fully passing input order immediately.
        # Check that boundary case before entering it, avoiding an empty winner list.
        first = Route(tuple(range(len(items))), ((1, ""),) * (len(items) - 1))
        search.eval([first], "original")
        if search.tested[first] < len(items) - 1 or search.valid(first):
            five_rules(search, cfg)
        trial["best_passed"] = max(search.tested.values())
        trial["status"] = "junctions" if trial["best_passed"] < len(items) - 1 else "target"
        trial["full_paths_checked"] = len(evaluations)
        for proposed in sorted(evaluations, key=search.key):
            if not search.valid(proposed):
                continue
            route = Route(proposed.order, proposed.joins, (index, side))
            evidence = evaluations[proposed]
            record = write_route(folder, dense, [("B", route)])[0]
            require(record["both_passed"] == len(items) - 1, "B 整链复核未通过。")
            trial["status"] = "verified"
            return dict(
                status="available",
                route=record,
                evidence=evidence,
                attempts=attempts,
                original_length=len(item.seq),
                original_candidate=item.seq,
                protected_positions=sorted(p + 1 for p in item.protected),
                junctions_sha256=digest(folder / "junctions.tsv"),
            )
    return dict(status="none_found" if choices else "ineligible", attempts=attempts)


def refresh(folder, lang=None):
    """The original report is immutable. The index can be regenerated after interruption."""
    from .plan_view import render

    config, original = verified_original(folder)
    result = load_preview(folder, config)
    a = original["routes"][0]
    summary = dict(
        A=dict(
            passed=a["passed"],
            total=a["total"],
            file="A.fasta",
            alerts=a["alerts"],
            tied=len(original["routes"]),
        ),
        rule6="not_needed" if not a["alerts"] else "not_requested",
        B=None,
    )
    if result:
        summary["rule6"] = result["status"]
        if result["status"] == "available":
            b = result["route"]
            summary["B"] = dict(
                passed=b["passed"], total=b["total"], file="preview/B.fasta", trim=b["trim"]
            )
            require(
                (folder / "preview/B.fasta").read_text() == fasta_record("B", b),
                "B 序列与审核记录不一致。",
            )
    require((folder / "A.fasta").read_text() == fasta_record("A", a), "A 序列与审核记录不一致。")
    render(folder, lang)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        path = Path(tmp) / "summary.json"
        save(path, summary)
        os.replace(path, folder / "summary.json")
    return summary


def preview(folder, args):
    config, original = verified_original(folder)
    if not original["routes"][0]["alerts"]:
        return refresh(folder, getattr(args, "lang", None))
    with (folder / ".preview.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("本批已有评估任务，稍后再次查看。") from exc
        if load_preview(folder, config) is not None:
            return refresh(folder, getattr(args, "lang", None))
        input_file = folder / "input.json"
        require(
            original["version"] == __version__
            and digest(input_file) == original["batch_sha256"]
            and digest(HERE / "protocol.json") == original["protocol_sha256"],
            "程序版本、输入或规则已变化，请重新运行原长方案。",
        )
        reference, image, source = paths(args)
        require(source == original["source"], "请提供与 A 相同的参考文件和评分环境。")
        with tempfile.TemporaryDirectory(prefix=".preview-", dir=folder) as tmp:
            work = Path(tmp)
            with evaluated_input(input_file, reference, image, args, work) as context:
                items, scores, _, screen, search = context
                require(scores.panel == original["hla"], "HLA 与原始输入不一致。")
                result = assess(work, original, items, scores, screen, search)
            result.update(
                parent_sha256=config["result_sha256"],
                batch_sha256=original["batch_sha256"],
                protocol_sha256=original["protocol_sha256"],
                executed=True,
            )
            require(
                digest(input_file) == original["batch_sha256"]
                and verified_original(folder)[0] == config,
                "计算中输入已发生变化，已保留原长结果。",
            )
            if result["status"] == "available":
                (work / "B.fasta").write_text(fasta_record("B", result["route"]))
            save(work / "result.json", result)
            work.rename(folder / "preview")
        return refresh(folder, getattr(args, "lang", None))


def export(folder, choice, output):
    config, original = verified_original(folder)
    if choice == "B":
        result = load_preview(folder, config)
        require(result and result["status"] == "available", "没有通过复核的方案 B。")
        route = result["route"]
    else:
        key = "R1" if choice == "A" else choice
        route = next((r for r in original["routes"] if r["name"] == key), None)
        require(route is not None, "请指定 A、B 或可用的 R 编号。")
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "result.fasta"
        path.write_text(fasta_record(choice, route))
        os.link(path, output)
