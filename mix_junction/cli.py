"""Linux commands for the local two-stage review."""

import argparse
import os
import sys
from pathlib import Path

from . import __version__
from .plans import export, preview, refresh
from .runtime import original_run


def environment_options(parser):
    parser.add_argument(
        "--reference", type=Path, help="Reviewed human FASTA (TUMOR_JUNCTION_REFERENCE)"
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--image", type=Path, help="Local licensed Apptainer image (TUMOR_JUNCTION_IMAGE)"
    )
    mode.add_argument("--scores", type=Path, help="Complete precomputed TSV or TSV.GZ")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent prediction jobs")


def parser():
    root = argparse.ArgumentParser(
        prog="mix-junction", description="Review mapped human tumour candidates locally."
    )
    root.add_argument("--version", action="version", version=__version__)
    commands = root.add_subparsers(dest="command", required=True)
    run = commands.add_parser(
        "run", help="Publish A first. Request the optional review with --rule6."
    )
    environment_options(run)
    run.add_argument("--fasta", type=Path, required=True)
    run.add_argument("--sources", type=Path, required=True)
    run.add_argument("--hla", type=Path, required=True)
    run.add_argument("--title", default="人源肿瘤候选", help="Label shown in the local report")
    run.add_argument("--out", type=Path, required=True, help="A new output directory")
    run.add_argument(
        "--rule6",
        action="store_true",
        help="If A has alerts, check the optional plan after writing A",
    )
    for name, text in (
        ("preview", "Evaluate the optional plan for an existing result"),
        ("open", "Serve the interactive page on localhost"),
        ("render", "Regenerate the offline report and summary"),
        ("export", "Export A, B or a tied original (R1, R2, ...)"),
    ):
        cmd = commands.add_parser(name, help=text)
        cmd.add_argument("result", type=Path)
        if name in ("preview", "open"):
            environment_options(cmd)
        if name == "export":
            cmd.add_argument("--choice", required=True)
            cmd.add_argument("--out", type=Path, required=True)
    return root


def describe(folder, summary):
    b = summary["B"]
    if b:
        print(f"B  {b['passed']}/{b['total']}  {folder / b['file']}")
    else:
        messages = {
            "not_needed": "A 无接头报警，已结束。",
            "not_requested": "可按需运行 preview 查看第六条。",
            "ineligible": "没有符合第六条条件的候选，保留 A。",
            "none_found": "本轮未找到同时通过接头和目标复核的 B，保留 A。",
        }
        print(messages[summary["rule6"]])
    print(folder / "report.html")


def main(argv=None):
    os.umask(0o077)
    p = parser()
    args = p.parse_args(argv)
    if getattr(args, "workers", 1) < 1:
        p.error("--workers 必须为正整数。")
    folder = (args.out if args.command == "run" else args.result).resolve()
    try:
        if args.command == "run":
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
            summary = preview(folder, args) if args.command == "preview" else refresh(folder)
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
        print(f"无法完成操作。{error}", file=sys.stderr)
        return 1
    return 0
