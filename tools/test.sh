#!/usr/bin/env bash
# Offline fixture checks for the Linux wheel
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
unset PYTHONPATH PYTHONHOME TUMOR_JUNCTION_REFERENCE TUMOR_JUNCTION_IMAGE
export PYTHONUTF8=1
lang=${2:-en}
case "$lang" in en|zh) ;; *) echo 'Use en or zh.' >&2; exit 2 ;; esac
message() {
    if [[ "$lang" == en ]]; then printf '%s\n' "$2"; else printf '%s\n' "$1"; fi
}
stop() { message "$@" >&2; exit 1; }
version=0.1.0rc3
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
    [[ -x "$vp" && -x "$cli" ]] || stop '请先执行 bash test.sh install。' 'Run bash test.sh install first.'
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
    message "打开 compare-$lang/report.html 对比 A、B。" "Open compare-$lang/report.html to compare A and B."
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
assert (data["A"]["passed"], data["A"]["total"]) == (1, 2)
assert data["rule6"] == "not_requested" and data["B"] is None
assert not Path("result/preview").exists()
result = json.loads(Path("result/result.json").read_text(encoding="utf-8"))
assert [r["best"] for r in result["rule_stages"] if isinstance(r["rule"], int)] == [0,1,1,1,1]
assert len(result["routes"][0]["sequence"]) == 69
PY
    message 'A 已验证。1/2 个接头通过。可执行 bash test.sh review zh 查看 B。' 'A verified. 1/2 junctions passed. Run bash test.sh review to check B.'
    echo result/report.html
    ;;
  review)
    ready
    [[ -s result/A.fasta && -s exported-A.fasta ]] || stop '请先执行 bash test.sh demo。' 'Run bash test.sh demo first.'
    "$cli" preview result --lang "$lang" --reference examples/demo/reference.fasta --scores examples/demo/scores.tsv.gz
    cmp result/A.fasta exported-A.fasta
    if [[ ! -e exported-B.fasta && ! -L exported-B.fasta ]]; then
        "$cli" export result --choice B --out exported-B.fasta --lang "$lang"
    fi
    cmp result/preview/B.fasta exported-B.fasta
    "$vp" -I - <<'PY'
import json
from pathlib import Path
data = json.loads(Path("result/summary.json").read_text(encoding="utf-8"))
assert data["rule6"] == "available" and data["B"]["passed"] == data["B"]["total"] == 2
review = json.loads(Path("result/preview/result.json").read_text(encoding="utf-8"))
assert len(review["route"]["sequence"]) == 80
assert review["evidence"] and all(r["passed"] and r["same_core"] for r in review["evidence"])
PY
    message 'B 已验证。2/2 个接头通过，A 未变。打开 result/report.html 比较。' 'B verified. 2/2 junctions passed. A is unchanged. Open result/report.html to compare.'
    ;;
  help|-h|--help)
    echo 'bash test.sh check|install|compare|demo|review [en|zh]'
    message 'demo 生成 A，review 复核 B。compare 一次完成两步。' 'demo generates A. review checks B. compare runs both stages together.'
    ;;
  *) exit 2 ;;
esac
