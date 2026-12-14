# Mix Junction Plans

在 Linux 上为已选定、能映射到人源参考蛋白的肿瘤候选肽生成本地串联方案。输入 1–50 条候选，命令行先交付原长 A。需要比较第六条时再评估备选 B，两份结果可独立下载。网页可离线查看，计算在使用者自己的 Linux 主机完成。

[English](README.en.md) · [下载双语版 v0.1.0rc2](https://github.com/zhiran-gif/mix-junction-linux/releases/tag/v0.1.0rc2)

## 先看 A、B 两个方案

下载并解压 `mix-test-0.1.0rc2.tar.gz`。直接打开 `compare-zh.html` 或 `compare-en.html`，无需安装。先看原长 A，点击“查看第六条结果”后会出现 A、B 两张卡片。可在右上角切换中文与 English，当前方案和展开的明细会保留。

| 验收内容 | 入口 | 预期结果 |
|---|---|---|
| 三条占位输入的界面演示 | `bash test.sh compare` | A 1/2，B 2/2。下载的是模拟文本，不执行预测 |
| 三条公开输入的离线计算 | `bash test.sh demo` | A 0/2，导出文件一致，第六条未启动 |
| 对同一公开结果进行复核 | `bash test.sh review` | 没有符合条件的 B，A 保持不变 |

在 Linux 终端用下列命令测试已下载的安装包。请在新的目录中解压。安装时需要从软件源或缓存取得 NumPy 和 SciPy。

```bash
tar -xzf mix-test-0.1.0rc2.tar.gz
cd mix-test-0.1.0rc2
bash test.sh check
bash test.sh install
bash test.sh compare
bash test.sh demo
bash test.sh review
```

测试脚本在命令末尾加 `en` 即可切换英文，例如 `bash test.sh compare en`。安装后可通过 `.venv/bin/mix-junction --lang en --help` 查看英文帮助。命令行直接运行 `mix-junction compare --out out/compare --lang en` 也能生成演示。已有计算结果可用 `mix-junction render out/demo --lang en` 重新生成默认英文报告。中文用 `--lang zh`。切换语言不会改变评分与导出序列。

## 从源码安装和离线试跑

需要 Python 3.11 或以上。下载源码后，在项目根目录执行以下命令。安装时 pip 会处理 NumPy 和 SciPy 依赖。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
mix-junction --version
bash examples/run-demo.sh --out out/demo
```

用浏览器打开 `out/demo/report.html`。在无桌面的服务器上，把这一个 HTML 文件带回本地即可查看和下载结果。报告含序列、分型和评分信息，请按原数据的权限保管。

演示使用三条公开的测试输入与配套计算分数，无需安装模型。以下命令在原长结果上单独查看第六条，并导出 A。样例覆盖没有合格备选的情况，程序会在网页说明原因。

```bash
mix-junction preview out/demo --reference examples/demo/reference.fasta --scores examples/demo/scores.tsv.gz
mix-junction export out/demo --choice A --out out/chosen.fasta
```

如使用预先构建的 wheel，可执行 `python -m pip install /path/to/tumor_junction_plans-0.1.0rc2-py3-none-any.whl`。演示文件随源码包分发。数据出处和使用范围见 [样例说明](examples/NOTICE.md)。

## 使用自己的输入

| 参数 | 文件要求 |
|---|---|
| `--fasta` | 候选 FASTA，每条标题的第一个词为唯一 ID |
| `--sources` | 制表符分隔，列名为 `id`、`accession`，与 FASTA 一一对应。若定位不唯一，可补 `start`、`end`、`variant`，双来源可补 `accession2`、`start2`、`end2` |
| `--hla` | JSON，含 `I`、`II` 两个非空型别数组 |
| `--reference` | 本地经审阅人源 UniProt FASTA，记录头含 `sp|` 和 `OX=9606`。坐标从 1 开始，包含两端 |

自有数据需要本地按许可安装的 [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) 2.2 和 [MixMHC2pred](https://github.com/GfellerLab/MixMHC2pred) 2.0.RC。可以将两个程序放入 PATH，或通过 `--image` 提供已有授权的 Apptainer 镜像。使用镜像时主机需要安装 Apptainer。软件包仅包含本项目代码和公开演示数据。离线评分表必须覆盖相同输入、型别和全部待查窗口，分数缺失会停止当前阶段。

在终端配置参考文件。若使用本机 PATH 中的预测程序，只需第一行。

```bash
export TUMOR_JUNCTION_REFERENCE=/path/to/reviewed-human.fasta
export TUMOR_JUNCTION_IMAGE=/path/to/licensed-models.sif
```

### 先拿到原长方案 A

```bash
mix-junction run --fasta peptides.fasta --sources sources.tsv --hla hla.json --out out/run1
```

默认只执行前五条规则，原长候选各用一次。找到全通过的合规整链可以提前结束。否则交付本轮已检验的最佳原长方案。多条并列时，报告提供切换按钮。

### 用户要求时再评估 B

```bash
mix-junction preview out/run1
```

也可直接运行 `mix-junction open out/run1`，在终端打印的本机链接中点击“查看第六条备选”，再点击“开始评估”。服务只监听本机，按 Ctrl+C 关闭。离线 HTML 可显示终端命令。单独运行预览时，须沿用 A 所用的参考和评分来源，可再次传入 `--reference` 及 `--image` 或 `--scores`。

### 已决定比较两套方案时一次运行

```bash
mix-junction run --fasta peptides.fasta --sources sources.tsv --hla hla.json --out out/run2 --rule6
```

程序先写好 A 和网页。A 的接头全部通过就结束。存在报警时，第六条可评估一条候选末端减少一位的方案。只有整链接头全部通过、受影响的目标在原型别下仍达标且原位核心和标记保护位置完整，才会交付 B。评估任务中断时 A 仍可用，再次执行 `preview` 可重试。已完成的预览可重复打开。

## 选择和下载

| 输出文件 | 用途 |
|---|---|
| `report.html` | 自包含网页，显示接头、差异和下载按钮 |
| `A.fasta`、`originals.fasta` | 首选原长链、全部并列原长链 |
| `preview/B.fasta` | 通过复核时写出的可选链 |
| `summary.json` | 批处理状态、通过数、报警位置和可用文件 |
| `result.json`、`junctions.tsv`、`windows.tsv.gz` | A 的整链、逐接头及逐窗口记录 |
| `preview/result.json` | 第六条状态、尝试记录和目标保留证据。B 可用时同目录另有接头和窗口记录 |

在网页中下载，或使用 `mix-junction export out/run1 --choice B --out out/selected-b.fasta` 另存已通过的 B。选项 A 对应第一条原长链，R2 等对应其他并列链。导出路径须为新文件。用 `mix-junction render out/run1` 可从已有结果重建页面。

`summary.json` 中的 `rule6` 可为 `not_requested`（等待用户选择）、`not_needed`（A 无报警）、`ineligible`（无合格候选）、`none_found`（本轮未找到合格 B）或 `available`（B 可用）。正常完成的搜索返回 0，具体是否全过请读取通过数和状态。输入、环境或计算错误返回非零。搜索有次数限制。接头通过和原目标保留均按项目的模型预测标准判定，实际免疫应答需要实验测定。

## 开发验证

```bash
python -m unittest discover -s tests -v
python -m pip install build
python -m build
```

GitHub Actions 在 Linux 上安装构建出的 wheel，并在仓库目录外运行公开样例。三条占位输入仅用于界面展示，不能作为计算验收依据。代码采用 MIT 许可，参见 [LICENSE](LICENSE)。
