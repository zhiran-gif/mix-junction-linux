#!/usr/bin/env bash
# Offline fixture checks for the Linux wheel
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
unset PYTHONPATH PYTHONHOME TUMOR_JUNCTION_REFERENCE TUMOR_JUNCTION_IMAGE
export PYTHONUTF8=1
lang=${2:-zh}
case "$lang" in zh|en) ;; *) echo 'Use zh or en.' >&2; exit 2 ;; esac
message() {
    if [[ "$lang" == en ]]; then printf '%s\n' "$2"; else printf '%s\n' "$1"; fi
}
stop() { message "$@" >&2; exit 1; }
version=0.1.0rc2
wheel="tumor_junction_plans-$version-py3-none-any.whl"
vp=.venv/bin/python
cli=.venv/bin/mix-junction
verify() {
    sha256sum --quiet -c SHA256SUMS || stop '请核实文件完整性。' 'File integrity check failed.'
}
check() {
    uname -sm
    [[ "$(uname -s)" == Linux ]] || stop '本包需要 Linux。' 'This bundle requires Linux.'
    verify
    local candidate
    for candidate in python3 python3.13 python3.12 python3.11 python; do
        command -v "$candidate" >/dev/null 2>&1 || continue
        if "$candidate" -IB -c 'import sys, venv, ensurepip; sys.exit(0 if (3, 11) <= sys.version_info[:2] <= (3, 13) else 1)' 2>/dev/null; then
            py="$candidate"
            "$py" -IB --version
            message '文件和环境检查通过。' 'File and environment checks passed.'
            return
        fi
    done
    stop '需要 Python 3.11–3.13，含 venv 和 ensurepip。' 'Python 3.11–3.13 with venv and ensurepip is required.'
}
ready() {
    verify
    [[ -x "$vp" && -x "$cli" ]] || stop '请先执行 bash test.sh install。' 'Run bash test.sh install en first.'
    [[ "$("$cli" --version)" == "$version" ]] || stop '已安装版本不匹配。' 'Installed version mismatch.'
}
case "${1:-help}" in
  check) check ;;
  install)
    check
    if [[ -e .venv || -L .venv ]]; then
        [[ ! -L .venv && -f ".venv/.mix-test-$version" && -x "$vp" ]] || stop '已有其他环境，请在新目录解压。' 'Existing environment found. Extract into a fresh directory.'
    else
        "$py" -I -m venv .venv
        touch ".venv/.mix-test-$version"
    fi
    unset PIP_USER PIP_PREFIX PIP_TARGET
    "$vp" -I -m pip --disable-pip-version-check --require-virtualenv install --no-user --only-binary=:all: "./$wheel"
    "$vp" -I -m pip check
    ready
    message "安装通过  mix-junction $version" "Installed mix-junction $version"
    ;;
  compare)
    ready
    "$cli" compare --lang "$lang" --out "compare-$lang"
    message "打开 compare-$lang/report.html，点击“查看第六条结果”。" "Open compare-$lang/report.html and select View rule 6 results."
    ;;
  demo)
    ready
    [[ ! -e result && ! -L result && ! -e exported-A.fasta && ! -L exported-A.fasta ]] || stop '结果已存在，请使用新目录。' 'Output exists. Use a fresh directory.'
    export PATH="$PWD/.venv/bin:$PATH"
    bash examples/run-demo.sh --lang "$lang" --out result
    "$cli" export result --choice A --out exported-A.fasta --lang "$lang"
    cmp result/A.fasta exported-A.fasta
    test -s result/report.html
    "$vp" -I - <<'PY'
import json
from pathlib import Path
data = json.loads(Path("result/summary.json").read_text(encoding="utf-8"))
assert (data["A"]["passed"], data["A"]["total"]) == (0, 2)
assert data["rule6"] == "not_requested" and data["B"] is None
assert not Path("result/preview").exists()
PY
    message '公开算例通过。A 有 0/2 个接头达标，符合预期。第六条未启动。' 'Public test passed. A has 0/2 passing junctions as expected. Rule 6 did not run.'
    echo result/report.html
    ;;
  review)
    ready
    [[ -s result/A.fasta && -s exported-A.fasta ]] || stop '请先执行 bash test.sh demo。' 'Run bash test.sh demo en first.'
    "$cli" preview result --lang "$lang" --reference examples/demo/reference.fasta --scores examples/demo/scores.tsv.gz
    cmp result/A.fasta exported-A.fasta
    "$vp" -I - <<'PY'
import json
from pathlib import Path
data = json.loads(Path("result/summary.json").read_text(encoding="utf-8"))
assert data["rule6"] == "ineligible" and data["B"] is None
assert not Path("result/preview/B.fasta").exists()
PY
    message '复核通过。该公开算例没有合格 B。A 保持不变。' 'Review passed. This public case has no eligible B. A is unchanged.'
    ;;
  help|-h|--help)
    echo 'bash test.sh check|install|compare|demo|review [zh|en]'
    message 'compare 演示 A/B 界面。demo 和 review 使用公开评分表。' 'compare shows a UI simulation. demo and review use a public score table.'
    ;;
  *) exit 2 ;;
esac
