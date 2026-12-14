# Three-input offline example

The test bundle, wheel and example reports all use Sample-1, Sample-2 and Sample-3. The inputs are in `demo/peptides.fasta`. The script runs the normal full-length search and optional review with a fixed offline regression table. The example checks the two exports, the 1/2 and 2/2 counts, and the original plan after review.

`TEST-I-*` and `TEST-II-*` are offline test identifiers. The table retains the alert ranks, reported junction minima and target evidence used by the example. Other background rows use the fixed test value 100 and a default class II offset of 1. These values are for software testing only. Use your own panel and scores for independent analysis. The test identifiers are rejected by the live predictor workflow.

The reference excerpt contains reviewed human UniProt entries [Q8IV38](https://www.uniprot.org/uniprotkb/Q8IV38/entry), [Q8WWW8](https://www.uniprot.org/uniprotkb/Q8WWW8/entry) and [Q9BXS9](https://www.uniprot.org/uniprotkb/Q9BXS9/entry). The separate regression test for an unavailable B uses the first three KRAS substitutions from the hotspots34 example and entry [P01116](https://www.uniprot.org/uniprotkb/P01116/entry). The UniProt Consortium distributes the reference records under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). FASTA headers retain the source versions.

Test scores are derived from MixMHCpred 2.2 and MixMHC2pred 2.0.RC outputs. Obtain predictors separately under the terms of [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) and [MixMHC2pred](https://github.com/GfellerLab/MixMHC2pred). The MIT license applies to the project code.

## 三条离线测试样例

安装包、wheel 和示例报告使用同一组 Sample-1、Sample-2、Sample-3。程序从 `demo/peptides.fasta` 读取输入，按常规流程计算 A，再按需评估 B。脚本核对 1/2、2/2 两个计数及导出文件，并确认 A 保持不变。

TEST 编号只用于随附的离线测试。测试表保留报警分值、报告中的接头最低分和目标复核证据。其余背景行使用固定测试值 100，II 类背景偏移量默认为 1。该表仅供软件验收，独立分析需使用自己的分型和评分。参考记录的来源、授权和模型版本见上文。
