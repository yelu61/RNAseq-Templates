# RNAseq-Templates 通路、统计图与报告专项审计

日期：2026-09-17。只读审计，不读取或调用任何 skill；未修改仓库或真实项目。下列脚本、数据和日志仅写入 `/tmp/rnaseq-audit-20260917-pathways/`。没有运行全测试集或重新分析真实项目。

## 结论

当前默认 General 的 ORA/GSEA/GSVA 关键统计链已有多项合理实现，不能笼统评价为“富集结果不准确”。真正的当前问题包括一个可选配对置换统计错误、报告 ORA 来源串混、缺失结果被写为阴性结果，以及报告复核完整性检查不足。代码中明确声明的 GSVA 不调整 batch 属于适用边界，不能当作已解决的批次推断，也不能说它暗中忽略 batch。

## 已确认问题

### P1：配对样本的 exact permutation 使用独立组置换空间

- 定位：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/pathway_utils.R:174`（174–183）；配对参数进入主检验在 134–137。
- 触发：调用公开函数 `pathway_group_comparison(..., pair_id=..., exact_permutation=TRUE)`。General 默认调用没有开启 `exact_permutation`，因此不要将此错误推广到默认 General GSVA 的配对 t 检验。
- 实现：主检验按 pair_id 配对，但敏感性统计从所有 control/treatment 值枚举 `combn(2*n,n)`，没有限制同一对象内交换。产生的 null distribution 不对应配对设计。
- 复现：`Rscript /tmp/rnaseq-audit-20260917-pathways/reproduce.R`，日志 `reproduce.log`。6 对样本共同基线 100:600、对内变化 1:6，主 paired-t P=0.005933545；函数 exact P=0.8722944、924 种排列。直接枚举每对 +/- 交换，正确配对 exact P=0.03125、64 种排列。
- 影响：同一行表的参数检验和“exact”列检验不同的交换假设，可能产生错误的稳健性结论。附加 Hedges g 也按独立两组 pooled SD 计算，应明确其效应量定义，不能暗称配对标准化效应。
- 最小整改：有 pair_id 时枚举/抽样对内交换；明确完整配对的使用范围；未实现时拒绝该参数组合。独立组 exact 枚举还需要规模上限，避免大样本组合数爆炸。

### P1：技术报告会把另一 comparison 的 ORA 条目归入当前 comparison

- 定位：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/reports/analysis_report.qmd:168`，同名 Rmd 副本有相同模式；实际调用在 Qmd:385–395。
- 触发：合法比较名存在后缀包含关系，例如 `A_vs_C` 和 `B_A_vs_C`，两者在同一主阈值目录有 ORA 输出。现有 General 比较名验证允许这两个唯一、安全的名称。
- 实现：`list.files(pattern=paste0("ORA.*",contrast,"\\.csv$"))` 的任意长度匹配会同时选入两个比较。`ora_top_terms()` 返回值只保留 GO/KEGG、方向、条目、Count/padj，丢掉文件名及真实 comparison，因此错误来源在表中不可见。
- 复现：`Rscript /tmp/rnaseq-audit-20260917-pathways/reproduce_report.R`。脚本直接读取并 eval 当前 Qmd 的完整 `ora_top_terms` 函数。查询 `A_vs_C` 返回其本身条目（padj=0.02），也返回仅存在于 `B_A_vs_C` 的条目（padj=0.001），后者被排到第一。
- 影响：HTML 中按 comparison 分节的生物学结果可能错误归属；原始 ORA CSV 数值未受影响。
- 最小整改：明确枚举 GO/KEGG × all/up/down 的精确文件名，保留 source_file 与 comparison，不用含 `.*` 的后缀搜索；Qmd/Rmd 同步回归。

### P2：叙述报告将缺失/不可读 ORA 文件写为“无显著条目”

- 定位：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/narrative_utils.R:27`（27–31、75–80）。
- 触发：调用 `make_report_citers(run_dir)$ora_terms(...)`，对应 run、tier、contrast 或方向文件不存在/不可解析。新版 ORA 对 disabled/not_applicable/failed 本来可能不生成结果 CSV。
- 复现：`reproduce.R` 用空 run 文件夹，输出 `MISSING_ORA_CITATION: （无显著条目）`。
- 影响：将没做、做不了、失败或拼错路径表述为成功的阴性分析。常规 narrative QA 不会因该字符串失败；文档要求人工核查不能替代返回语义正确。
- 最小整改：读取 `ORA_job_status.csv`，区分 successful empty、not_applicable、disabled、failed、missing/unreadable。只有成功且零条目才写“无显著条目”；其余返回明确状态或异常。

### P2：report-review 校验未验证复核项目集合完整

- 定位：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/report_utils.R:375`（375–399）；上游 render:55–57 保留已存在表，`tools/render_report.R:38` 调用 publish 检查。
- 触发：表格被筛选、清空或误删若干复核行，保留必需列和剩余行的批准字段。
- 复现：`reproduce.R` 对 `report_review_items()[0,]` 和只保留 1/10 项的批准表调用 `validate_report_review(...,require_signoff=TRUE)`，均返回 TRUE。
- 影响：项目声称“所有设计/QC/对比/富集等复核项已完成”的完整性检查并不成立。这是复核记录准确性问题，不是建议额外增加人类权限门槛。
- 最小整改：校验预期 item_id 全集、无重复及非空记录；如果允许扩展项，至少要求 canonical 全集为其子集。旧版表明确迁移或标出缺项。

### P2：TF 活性分数差值标为 log2 fold change

- 定位：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/General/pipeline.R:699`、712–718、741；配置 `templates/General/config.R:103`。
- 触发：开启可选 TF 模块且产生差异 TF 图。
- 实现：limma 输入是 VIPER normalized enrichment scores，输出列名虽为 `logFC`，实际单位是输入分数的线性对比；图轴却写 `Log2 Fold Change (TF Activity)`，配置也称 `TF_LFC_CUTOFF`。
- 影响：NES 差 1 被误解为活性二倍变化。NES 可为负，不能按 RNA 表达倍数解释。
- 最小整改：图轴写 activity-score difference / delta NES，导出显式单位列，阈值用 activity-difference 名称并保留旧配置兼容。
- 证据边界：属于直接代码量纲核对，未运行 TF 算法，因为本机当前 R 库缺少 viper 和 dorothea。`method="none"` 接收 VST 是否满足预期 signature 语义还需单独对照验证，不能据此直接断言整个 TF 推断算法错误。

## 其他明确限制及整改方向（不混同确定数值错误）

1. **GSVA/单基因二次检验不承接 batch 模型。** `pipeline.R:389–400,489–491` 明确 warning；GSVA 输入仍是 VST。若 batch 影响/不平衡显著，组分数检验不能代表已控制 batch 的条件效应，尽管 DESeq2 主模型可控制它。建议新增与主设计一致的 score-level 线性模型，并在结果表中保存 formula、协变量、pairing 与 correction-family。目前 GSVA 的 CSV 和箱线图确实共享同一张全 set×comparison BH 表（397–444），这是优点。
2. **背景优于全基因组默认，但仍需 per-comparison 可检验性审计。** `pipeline.R:188–197` 使用经过低表达过滤的 countData 行转 Entrez 作为宇宙；DEG selection 来自同一个结果表，正常 General 调用不会凭空引入背景外基因。但 universe 不区分某个对比中 pvalue/padj 为 NA 的基因，且没有 gene-length/selection-bias 校正。应输出 mapped/testable/background 数与实际名单，按预设策略讨论 independent filtering、异常值和选择偏差，不能宣称表达背景自动消除所有富集偏差。
3. **ID 映射还不够透明。** `enrichment_utils.R:3–24` 固定 SYMBOL→ENTREZ，Entrez 重复保留第一项，没有每个对比的完整映射损失/歧义报告。不同参考版本、symbol别名/一对多映射可能改变集合与排序。建议显式记录映射表、去重策略、丢失率与一对多情况；稳定 gene ID 作为上游矩阵接口会更利于追踪。
4. **检验家族须描述清楚。** ORA 多 tier、多方向、多 comparison 是多个分析家族，GO BP/CC/MF 分开 BH（`run_frozen_go_ora`），compareCluster 使用保存值，没有全研究层面的 FDR 声明。GSEA ALL 的 family 由该次 eligible reference 决定，不能把 ORA/GSEA/GSVA 的 P 值当相互独立复现。已声明 sensitivity/nominal-P 为探索是正确方向。
5. **先进性是成熟主流方法集成。** 存在标准化 ORA、preranked GSEA、GSVA/ssGSEA/zscore/PLAGE helper、可选 DoRothEA/VIPER；尚不是复杂设计通路推断全面方案。按项目需求可补 CAMERA/ROAST 等保留设计与基因相关性的检验、goseq 选择偏差敏感性，而非为了“先进”无差别堆模块。
6. **绘图覆盖尚不能等于完成。** `plot_utils.R:1302–1314` 对两个 network 图仍 `try(...,silent=TRUE)`，图失败不会自动抛给 ORA job 外层。因此 ORA 数值成功不代表全部承诺图均成功。这是交付/可观测性问题，不是 ORA pvalue 错误。
7. **主题与证据表达。** 当前 GSEA 主图、主题图、报告明确筛掉 unusable / 非显著条目并区分正负 NES 与 literal activation。主题字典仍属人工关键词分类，颜色/面积没有表达 NES 方向，不宜把主题图解读为激活热图。`gnes` 引用按描述首个部分匹配，使用者仍需确认唯一 term ID 和 FDR。

## 独立数值正向核验

### ORA 背景和超几何计算

命令：`Rscript /tmp/rnaseq-audit-20260917-pathways/check_ora.R`。

使用真实 OrgDb 的 100 个一对一 symbol/Entrez，冻结的 target 集含 20 个背景基因，8 个 query 全落 target。执行真实 `run_ora_job` 并与 base R `phyper(7,20,80,8,lower.tail=FALSE)` 对比：

- ORA status=completed；GeneRatio=8/8；BgRatio=20/100；FoldEnrichment=5。
- 两方 nominal P 均为 `6.769382e-07`，绝对差 0；result universe 长度 100。
- 该极小测试家族 qvalue 估计发出 NA 警告；未将它声称为 q-value 有效性验证。nominal P 与显式背景核验通过。

### GSEA 排名、大小门槛、方向和 BH

命令：`Rscript /tmp/rnaseq-audit-20260917-pathways/check_gsea.R`。

构造 200 个基因，所有 gene pvalue/padj=1，仍完整进入默认 `stat` 排名；冻结 5 个集合，其中 1 个仅重叠3基因被排除，一个原始621基因但实际重叠21仍保留。真实 `run_gsea_with_reference` 输出4集合，顶部集合 NES=3.0573、底部 NES=-3.2291；BH 与独立 `p.adjust(...,"BH")` 最大绝对差 `2.71e-20`。输入重叠与完整 reference_size 分别记录。极小 P 由后端 eps 截至 `1e-10` 并发出明确警告，不是精确更小 P 的验证。

当前实现把 gene `stat` 从 DESeq2 未 shrink 的检验统计量保存（`deg_utils.R:66–79`），GSEA 不使用仅命中的 DEG，也不随 threshold tier 重跑（General:291–324）。这些是科学合理的选择。

## 已撤销的初步怀疑

初看文件匹配正则怀疑 GSEA `_quality.csv` 被当 comparison，但完整调用链 `reports/analysis_report.qmd:442` 已显式排除。该项**不是当前缺陷**。`reproduce_report.R` 现直接执行 Qmd 的完整 list/filter/extract 原始代码，确认只有 `A_vs_C`；此正向证据见重新生成的 `reproduce_report.log`。不能把孤立正则的反例当当前报告反例。

## 参考原文（供主审稿整合，非 skill）

- [limma 官方手册：CAMERA 与 gene correlation](https://bioconductor.org/packages/release/bioc/manuals/limma/man/limma.pdf)
- [CAMERA 原始论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3458527/)
- [goseq 官方 vignette：RNA-seq gene selection/length bias](https://www.bioconductor.org/packages/release/bioc/vignettes/goseq/inst/doc/goseq.pdf)
- [VIPER 官方手册：signature method 与 NES](https://bioconductor.org/packages/release/bioc/manuals/viper/man/viper.pdf)
- [DoRothEA 官方 source/wrapper 示例](https://github.com/saezlab/dorothea/blob/master/R/viper_wrapper.R)

环境：R 4.6.1；clusterProfiler 4.20.0。上述数值核验仅支持对应分支/输入案例，不能替代所有真实项目、所有生物学前提或其他模板的审查。
