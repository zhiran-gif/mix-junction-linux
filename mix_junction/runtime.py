"""Run a reviewed human input locally, independently of the installation directory."""

import csv
import gzip
import os
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path

from . import __version__
from .binding import discover
from .chain import Evaluation
from .inputs import LIMIT, read_batch
from .intact_search import five_rules
from .order_input import stage_input
from .run_batch import HERE, MODELS, PROTOCOL, components, digest, evaluate_output, require, save
from .scoring import Scores


def paths(args):
    reference = args.reference or os.environ.get("TUMOR_JUNCTION_REFERENCE")
    require(reference, "需要 --reference 或环境变量 TUMOR_JUNCTION_REFERENCE。")
    reference = Path(reference)
    require(reference.is_file(), "无法读取参考 FASTA。")
    image = args.image or (None if args.scores else os.environ.get("TUMOR_JUNCTION_IMAGE"))
    if args.scores:
        require(args.scores.is_file(), "无法读取 --scores 指定的评分表。")
        source = {"method": "table", "sha256": digest(args.scores)}
    elif image:
        image = Path(image)
        require(image.is_file(), "找不到本地模型镜像。")
        require(shutil.which("apptainer"), "请先安装 Apptainer，或使用已配置的本机预测程序。")
        source = {"method": "image", "sha256": digest(image)}
    else:
        programs = ("MixMHCpred", "MixMHC2pred")
        require(
            all(shutil.which(p) for p in programs),
            "PATH 缺少预测程序。可使用 --image 指定已授权的本机镜像，或用 --scores 读取完整评分。",
        )
        source = {"method": "path", "executables": {p: digest(shutil.which(p)) for p in programs}}
    source["reference_sha256"] = digest(reference)
    return reference, image, source


class TableScores(Scores):
    """Retain the same strict table coverage check as the public reader."""

    def __init__(self, panel, table):
        super().__init__(panel, table=table)
        require(self.meta["models"] == MODELS, "评分表模型版本与 protocol.json 不匹配。")
        require(
            all(set(v) == set(panel[k[0]]) for k, v in self.data.items()), "评分表含缺少型别的行。"
        )
        self.alert_keys = {
            k for k, vals in self.data.items() if any(r < LIMIT[k[0]] for r, _ in vals.values())
        }


@contextmanager
def evaluated_input(input_file, reference, image, args, folder):
    items, panel, scan = read_batch(input_file, reference, offline=bool(args.scores))
    require(scan, "该入口使用原肽自动扫描。请提供原肽 FASTA、来源 TSV 和 HLA JSON。")
    require(all(panel.values()), "完整评估需要 I、II 两类分型。")
    scorer, screen, search = components()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        scores = TableScores(panel, args.scores) if args.scores else scorer(panel, image, pool)
        items, stats = discover(items, scores, folder)
        yield items, scores, stats, screen, search


def write_route(folder, ev, routes):
    records = []
    with (
        gzip.open(folder / "windows.tsv.gz", "wt") as raw,
        (folder / "junctions.tsv").open("w") as compact,
    ):
        windows = csv.writer(raw, delimiter="\t", lineterminator="\n")
        windows.writerow(
            "route junction start end class peptide context allele rank decision".split()
        )
        joins = csv.writer(compact, delimiter="\t", lineterminator="\n")
        joins.writerow(
            "route junction left right bridge rule allowed passed min_I min_II alerts_I alerts_II".split()
        )
        for name, route in routes:
            record = evaluate_output(ev, route, name, windows, joins)
            require(
                record["whole_route_admissible"]
                and sorted(route.order) == list(range(len(ev.items))),
                "整链复核失败。",
            )
            records.append(record)
    return records


def fasta_record(name, route):
    return f">{name} passed={route['passed']}/{route['total']}\n{route['sequence']}\n"


def original_run(args):
    from .plans import refresh

    out = args.out.resolve()
    require(not out.exists(), "输出目录已存在，请指定新目录。")
    reference, image, source = paths(args)
    args.reference = reference
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".mix-") as tmp:
        folder = Path(tmp) / "run"
        folder.mkdir()
        input_file = stage_input(args, folder)
        with evaluated_input(input_file, reference, image, args, folder) as context:
            items, scores, stats, screen, search_cls = context
            cfg = PROTOCOL["search"]
            search = search_cls(screen(items, scores))
            winners, stages = five_rules(search, cfg)
            require(all(not r.trim for r in search.tested), "原长计算中检测到意外裁剪。")
            records = write_route(
                folder, Evaluation(items, scores), [(f"R{i}", r) for i, r in enumerate(winners, 1)]
            )
            require(
                all(r["passed"] == search.tested[w] for r, w in zip(records, winners)),
                "整链评分与搜索结果不一致。",
            )
            info = dict(
                version=__version__,
                mode="search",
                active_rules=[1, 2, 3, 4, 5],
                protocol_sha256=digest(HERE / "protocol.json"),
                batch_sha256=digest(input_file),
                source=source,
                hla=scores.panel,
                model_versions=MODELS,
                candidates=len(items),
                rule_stages=stages,
                rule6=dict(executed=False, suggested=bool(records[0]["alerts"])),
                original_scan={k: v for k, v in stats.items() if k != "candidates"},
                routes=records,
            )
        save(folder / "result.json", info)
        (folder / "A.fasta").write_text(fasta_record("A", records[0]))
        (folder / "originals.fasta").write_text(
            "".join(fasta_record(r["name"], r) for r in records)
        )
        save(
            folder / "review.json",
            dict(
                title=args.title,
                lang=getattr(args, "lang", None) or "en",
                result_sha256=digest(folder / "result.json"),
                junctions_sha256=digest(folder / "junctions.tsv"),
            ),
        )
        refresh(folder)
        require(not out.exists(), "输出目录已被另一进程使用。")
        folder.rename(out)
    return records[0]
