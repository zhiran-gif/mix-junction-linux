"""Localize presentation only. Result files and exit codes stay language-neutral."""

from contextvars import ContextVar

language = ContextVar("language", default="en")


def t(zh, en):
    return en if language.get() == "en" else zh


ENGLISH = {
    "需要 --reference 或环境变量 TUMOR_JUNCTION_REFERENCE。": "Provide --reference or set TUMOR_JUNCTION_REFERENCE.",
    "无法读取参考 FASTA。": "Cannot read the reference FASTA.",
    "无法读取 --scores 指定的评分表。": "Cannot read the table specified by --scores.",
    "找不到本地模型镜像。": "Local model image not found.",
    "请先安装 Apptainer，或使用已配置的本机预测程序。": "Install Apptainer or use the predictors configured on this host.",
    "PATH 缺少预测程序。可使用 --image 指定已授权的本机镜像，或用 --scores 读取完整评分。": "Predictors are missing from PATH. Supply a licensed local image with --image or a complete table with --scores.",
    "评分表模型版本与 protocol.json 不匹配。": "The score table model versions differ from protocol.json.",
    "评分表含缺少型别的行。": "Some score table rows lack required alleles.",
    "该入口使用原肽自动扫描。请提供原肽 FASTA、来源 TSV 和 HLA JSON。": "Provide the original candidate FASTA, source TSV and HLA JSON.",
    "完整评估需要 I、II 两类分型。": "Both class I and class II alleles are required.",
    "整链复核失败。": "Full-chain verification failed.",
    "输出目录已存在，请指定新目录。": "Output directory already exists. Choose a new directory.",
    "原长计算中检测到意外裁剪。": "Unexpected trim in the full-length analysis.",
    "整链评分与搜索结果不一致。": "Full-chain scores differ from the search results.",
    "输出目录已被另一进程使用。": "Another process claimed the output directory.",
    "原长结果文件有变化，请核对。": "Original result files have changed. Check the files.",
    "需要前五条的原长结果。": "Full-length results from rules 1–5 are required.",
    "原长方案校验失败。": "Full-length plan verification failed.",
    "备选方案与原长结果不匹配。": "The alternative belongs to a different original result.",
    "无法识别评估状态。": "Unrecognized review status.",
    "备选方案的复核证据不完整。": "The evidence for the alternative plan is incomplete.",
    "目标坐标复核失败。": "Target coordinates failed verification.",
    "B 整链复核未通过。": "B failed the full-chain check.",
    "B 序列与审核记录不一致。": "B differs from the review record.",
    "A 序列与审核记录不一致。": "A differs from the review record.",
    "本批已有评估任务，稍后再次查看。": "A review is already running for this batch. Check again later.",
    "程序版本、输入或规则已变化，请重新运行原长方案。": "The version, inputs or rules have changed. Run the full-length analysis again.",
    "请提供与 A 相同的参考文件和评分环境。": "Use the same reference and score source as for A.",
    "HLA 与原始输入不一致。": "The HLA panel differs from the original input.",
    "计算中输入已发生变化，已保留原长结果。": "Input changed during review. A remains available.",
    "没有通过复核的方案 B。": "There is no verified B to export.",
    "请指定 A、B 或可用的 R 编号。": "Specify A, B or an available R number.",
    "接头明细与整链不匹配。": "Junction details do not match the full chain.",
}
