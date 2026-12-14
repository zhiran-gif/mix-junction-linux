"""Linux commands for the local two-stage review."""

import argparse
import os
import sys
from pathlib import Path

from . import __version__
from .i18n import ENGLISH, language, t
from .plans import export, preview, refresh
from .runtime import original_run


def environment_options(cmd):
    cmd.add_argument(
        "--reference",
        type=Path,
        help=t("经审阅的人源参考 FASTA", "Reviewed human FASTA") + " (TUMOR_JUNCTION_REFERENCE)",
    )
    mode = cmd.add_mutually_exclusive_group()
    mode.add_argument(
        "--image",
        type=Path,
        help=t("已授权的 Apptainer 镜像", "Licensed Apptainer image") + " (TUMOR_JUNCTION_IMAGE)",
    )
    mode.add_argument(
        "--scores",
        type=Path,
        help=t("完整的离线评分表 TSV 或 TSV.GZ", "Complete score table in TSV or TSV.GZ format"),
    )
    cmd.add_argument(
        "--workers", type=int, default=4, help=t("并发任务数", "Concurrent prediction jobs")
    )


def language_option(cmd):
    cmd.add_argument(
        "--lang",
        choices=["zh", "en"],
        default=argparse.SUPPRESS,
        help=t(
            "语言，默认为中文。English: --lang en",
            "Language for messages and report. Default is Chinese.",
        ),
    )


def parser():
    root = argparse.ArgumentParser(
        prog="mix-junction",
        description=t(
            "在本机查看人源肿瘤候选的串联方案。", "Review mapped human tumour candidates locally."
        ),
        allow_abbrev=False,
    )
    root.add_argument("--version", action="version", version=__version__)
    language_option(root)
    commands = root.add_subparsers(dest="command", required=True)

    def command(name, zh, en):
        cmd = commands.add_parser(name, help=t(zh, en), description=t(zh, en), allow_abbrev=False)
        language_option(cmd)
        return cmd

    demo = command(
        "compare",
        "生成三条占位数据的 A/B 界面示例，不运行预测。",
        "Generate a three-input A/B interface simulation without predictions.",
    )
    demo.add_argument(
        "--out", type=Path, required=True, help=t("新输出目录", "New output directory")
    )
    run = command(
        "run",
        "先生成原长 A。可用 --rule6 评估备选。",
        "Generate A first. Request the optional review with --rule6.",
    )
    environment_options(run)
    run.add_argument("--fasta", type=Path, required=True, help=t("候选 FASTA", "Candidate FASTA"))
    run.add_argument(
        "--sources", type=Path, required=True, help=t("来源 TSV", "Source mapping TSV")
    )
    run.add_argument("--hla", type=Path, required=True, help=t("分型 JSON", "HLA JSON"))
    run.add_argument(
        "--title", help=t("自定义报告标题，切换语言时保留", "Custom title kept in both languages")
    )
    run.add_argument(
        "--out", type=Path, required=True, help=t("新输出目录", "New output directory")
    )
    run.add_argument(
        "--rule6",
        action="store_true",
        help=t("保存 A 后，如有报警则评估第六条", "Check rule 6 if A has alerts, after writing A"),
    )
    for name, zh, en in (
        ("preview", "为已有结果评估备选方案", "Evaluate the optional plan for an existing result"),
        ("open", "在本机启动交互报告服务", "Serve the interactive page on localhost"),
        ("render", "重新生成离线报告和摘要", "Regenerate the offline report and summary"),
        ("export", "导出 A、B 或并列原长结果", "Export A, B or a tied original (R1, R2, ...)"),
    ):
        cmd = command(name, zh, en)
        cmd.add_argument("result", type=Path, help=t("已有结果目录", "Existing result directory"))
        if name in ("preview", "open"):
            environment_options(cmd)
        if name == "export":
            cmd.add_argument("--choice", required=True, help="A / B / R1 / R2 / ...")
            cmd.add_argument("--out", type=Path, required=True, help=t("新文件", "New output file"))
    return root


def describe(folder, summary):
    b = summary["B"]
    if b:
        print(f"B  {b['passed']}/{b['total']}  {folder / b['file']}")
    else:
        messages = {
            "not_needed": t("A 无接头报警，已结束。", "A has no alerts. Review is unnecessary."),
            "not_requested": t(
                "可按需运行 preview 查看第六条。", "Run preview to check rule 6 if needed."
            ),
            "ineligible": t(
                "没有符合第六条条件的候选，保留 A。",
                "No candidate qualifies for rule 6. A is available.",
            ),
            "none_found": t(
                "本轮未找到同时通过接头和目标复核的 B，保留 A。",
                "No B passed both checks. A is available.",
            ),
        }
        print(messages[summary["rule6"]])
    print(folder / "report.html")


def main(argv=None):
    os.umask(0o077)
    first = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    first.add_argument("--lang", choices=["zh", "en"])
    options, _ = first.parse_known_args(argv)
    token = language.set(options.lang or "zh")
    try:
        return execute(argv)
    finally:
        language.reset(token)


def execute(argv):
    p = parser()
    args = p.parse_args(argv)
    if getattr(args, "workers", 1) < 1:
        p.error(t("--workers 必须为正整数。", "--workers must be a positive integer."))
    folder = (args.out if args.command in ("run", "compare") else args.result).resolve()
    try:
        if args.command == "compare":
            from .demo import render_demo

            render_demo(folder, language.get())
            print(t("界面模拟，未运行预测。", "Interface simulation. No predictions were run."))
            print(folder / "report.html")
        elif args.command == "run":
            a = original_run(args)
            print(f"A  {a['passed']}/{a['total']}  {folder / 'A.fasta'}", flush=True)
            print(folder / "report.html", flush=True)
            if args.rule6 and a["alerts"]:
                describe(folder, preview(folder, args))
        elif args.command == "open":
            from .local_review import serve

            serve(folder, args)
        elif args.command == "export":
            export(folder, args.choice, args.out)
            print(args.out)
        else:
            summary = (
                preview(folder, args)
                if args.command == "preview"
                else refresh(folder, getattr(args, "lang", None))
            )
            describe(folder, summary)
    except KeyboardInterrupt:
        return 130
    except (
        OSError,
        ValueError,
        RuntimeError,
        ImportError,
        KeyError,
        TypeError,
        IndexError,
    ) as error:
        message = str(error)
        if language.get() == "en":
            message = ENGLISH.get(message, message)
        print(t("无法完成操作。", "Operation failed. ") + message, file=sys.stderr)
        return 1
    return 0
