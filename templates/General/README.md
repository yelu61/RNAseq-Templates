# General 模板 — notebook 与 CLI 共用分析工作流

`notebooks/RNAseq_General.ipynb` 是主要交互入口，可以逐 cell 配置、执行、查看
中间对象和图；`run_analysis.R` 用于批量或无人值守运行。两者调用
`RNAseq_lib/general_workflow.R` 与本目录 `pipeline.R` 中同一套 14 阶段实现。
正式分析的判断依据是执行记录、产物验收和科学审阅，不要求把 notebook
转换成项目脚本。完整接口和交付约定见 [General workflow contract](../../references/GENERAL_WORKFLOW.md)。

## 用法

人源肿瘤小鼠移植模型见[双物种 General 联合分析](../../references/XENOGRAFT.md)。
先分别拟合 human graft 和 mouse host，再由分析 skill 通过本目录的
`xenograft.R` 核对同一批动物的效应、通路及配体–受体候选。

固定 backend 版本，只复制并修改 `config.R`：输入路径、样本、分组、比较、
配对/批次、阈值、基因集和 `KEY_GENES`。真实项目不复制 runner、共享 helper
或标准补图/打包脚本。推荐使用绝对输入路径并显式声明输出目录。

```r
lib_dir <- "/path/to/pinned/RNAseq-Templates/RNAseq_lib"
source(file.path(lib_dir, "general_workflow.R"))
wf <- create_general_workflow(
  "/path/to/project/workflows/bulk-rnaseq/config/config.R",
  "/path/to/project/analysis/runs/primary", lib_dir
)
run_general_stage(wf, "input")     # 可放在独立 notebook cell 中
run_general_stage(wf, "qc")
run_general_workflow(wf)           # 完成剩余阶段
```

同一配置也可以通过 CLI 运行：

```bash
export RNASEQ_LIB_DIR="/path/to/pinned/RNAseq-Templates/RNAseq_lib"
Rscript /path/to/pinned/RNAseq-Templates/templates/General/run_analysis.R \
  /path/to/project/workflows/bulk-rnaseq/config/config.R \
  /path/to/project/analysis/runs/primary
```

命令形式是 `run_analysis.R CONFIG [RUN_DIR]`；省略第二个参数时，以调用目录
作为输出位置。`load_general_workflow(run_dir)` 可读取保存的 checkpoint，并
核对输入、配置和后端校验和。更换样本、输入或统计设计时新建完整分析。

<a id="general-handoff"></a>

## 从双端 FASTQ 接入 General

已有矩阵的项目保持 `HANDOFF_FILE <- NULL`。双端 bulk FASTQ 由
`bulk-rnaseq-upstream` 或 Upstream-Pipelines 的 HISAT2/featureCounts 流程处理。
启用上游配置中的五项 `HANDOFF_*`、MultiQC 和链特异性证据后，保留完整的
`handoff/` 目录。只复制 `manifest.json` 无法重跑。

从 RNAseq-Templates 根目录先验证交接包。该模式需要 Python 3.9+ 和 R 包 `jsonlite`。

```bash
python3 tools/bulk_handoff.py --manifest /project/upstream/handoff/manifest.json
```

例如，样本表使用 `Control` 和 `Treatment`，同一受试者的两个样本共享一个
`pair_id`。先检查 `sample_qc.tsv`、MultiQC、样本与受试者对应关系，再按需调整以下项目配置。

```r
HANDOFF_FILE <- "/project/upstream/handoff/manifest.json"
SPECIES <- "human"
GROUP_LEVELS <- c("Control", "Treatment")
COMPARISONS <- list(c("Treatment_vs_Control", "Treatment", "Control"))
DESIGN_FORMULA <- ~ pair_id + condition
RUN_ORA <- RUN_GSEA <- RUN_GSVA <- RUN_TME <- RUN_TF_ANALYSIS <- FALSE
KEY_GENES <- character()
```

独立样本没有 `pair_id` 时使用 `~ condition`，有批次时按设计审查后选用加性公式。
重复患者需要在设计中显式建模 `patient_id` 或提供与之对应的配对块。
按问题另行开启富集、逆转等模块。临床或技术重复仍需核对独立实验单位。

按上节运行 CLI 或 notebook。相对路径从 `RUN_DIR` 解析。
`counts.tsv`、`samples.tsv` 和 `features.tsv` 决定计数、样本顺序、稳定 ID、展示名及
外显子长度。不要另外指定冲突的矩阵、样本表、注释或列选择。交接包不含 biotype，
因此不会使用模板默认的 protein_coding 筛选。物种或输入文件有冲突时停止运行。

保存并核对 `0-Config/upstream_handoff.json`、`run_inputs.csv` 和
`0-Config/design_matrix.csv`。技能执行时另在分析规范里配置 `inputs.handoff`，
其路径相对规范文件解析。详见[交接契约与跨仓测试](../../references/GENERAL_WORKFLOW.md#bulk-rnaseq-handoff-v1)。

## 真实项目推荐目录

不要把 runner 放进 `notebooks/` 后直接运行。相对路径会以当前工作目录
为根，从而把全部 DEG、GSEA 和图形堆到 notebook 旁边。推荐每次运行使用
不可覆盖的原生产物目录，再导出可独立分享的完整模块结果：

```text
workflows/bulk-rnaseq/config/config.R   # 新建 v2 项目的配置位置
workflows/bulk-rnaseq/notebooks/RNAseq_General.ipynb
analysis/runs/<analysis_id>/     # 完整分析及来源记录
analysis/runs/<derivative_id>/   # 需要时，只保存下游变更
results/README.html             # 本地导航
results/MANIFEST.tsv            # 文件来源与校验和
results/01_qc/                  # 各模块内部 tables/ 与 figures/
results/02_degs/                # DEG 与 ORA 使用一致的阈值子目录
results/03_ORA/
results/04_GSEA/
results/05_custom_genes/
```

已有项目保留其规范目录，不因接入工作流自动迁移。使用有意义的分析名称，
在项目索引中记录当前交付来源；不让分享者到多个历史 `v*` 目录寻找结果。
导出器保存实体文件，收件人不需要原始 run 或符号链接。

以上模块布局是一次性导出的默认值，不要求按 panel 或 Fig 编号组织。
持续更新的项目使用[成果管理接口](../../references/RESULTS_LIFECYCLE.md)：
选择登记过的成果并自由指定展示路径，更新当前 `results/`、保留一次回退，
在投稿或结题时冻结独立交付包。后端仍保存完整阈值和阶段结果。

`config.R` 的 `RUN_ROLE`、`PARENT_RUN_ID`、`RUN_CHANGE_NOTE` 和
`RUN_RETENTION` 记录 candidate/canonical/sensitivity 等生命周期信息。完成
多个 run 后执行 `Rscript /path/to/backend/tools/build_run_registry.R /path/to/project/analysis/runs`，
生成 `RUN_REGISTRY.csv`。新版 `run_inputs.csv` 校验已声明的主/辅助/参考文件，
`run_runtime.csv` 记录 R/包版本。只有完整 schema-v2 签名才参与候选重复分组；
General 的在线 KEGG 参考未留存，因此不满足完整条件。`duplicate_of` 不能
作为自动清理依据；详见 [冻结审计](../../references/FREEZE_AUDIT.md)。

## 可选分析开关(config.R)

真实项目优先提供 `SAMPLE_METADATA_FILE`（CSV/TSV）和 `SAMPLE_ID_COLUMN`。
表中 `sample`（或指定 ID 列）必须与计数矩阵列名精确对应，`condition` 必填；
`pair_id`、`batch` 和其他协变量按样本 ID 对齐。该表存在时覆盖配置中的
`SAMPLE_NAMES/GROUPS/PAIR_ID/BATCH_VECTOR`；样本名重命名应在交付输入前明确完成。
例如 `DESIGN_FORMULA <- ~ batch + age + condition`。默认只接受可估计的加性条件比较。
可显式配置一个分类交互项、各对比的水平权重与可选的整体 LRT，详见
[锁定执行、外部矩阵和配对交互示例](../../references/PRODUCTION_GENERAL.md)。
缺变量、秩亏、没有残差自由度、未声明的交互或变换项会停止。
`pair_id` 存在时进入配对设计；同组比较及重名比较无效。
实际样本、设计矩阵和对比权重保存在 `0-Config/`。

General 的 GSVA、单基因和 TME 统计：只有 condition/pair_id 时沿用配置的
独立/配对检验；含其他协变量时采用相同加性设计的普通线性模型，保存效应、SE、
95% CI、P 和校正 P。每份统计表的全部特征 × 指定比较构成校正家族，图读取该表。
图中原始分组分布与经协变量调整的效应是不同的量，调整效应标签会注明。
这些 VST/score 层面的统计是辅助解释，单基因主推断仍使用 counts 模型结果。
RunReview 的新衍生分析也继承已保存设计；不改变原 run。

| 开关 | 作用 | 依赖 |
|---|---|---|
| `RUN_ORA` / `RUN_GSEA` / `RUN_GSVA` | 分别控制 ORA、全排序 GSEA、自定义基因集评分 | 对应富集/评分依赖及参考 |
| `RUN_KEGG` | 显式启停 KEGG ORA/GSEA | 在线服务或配置的冻结参考 |
| `RUN_TF_ANALYSIS` | DoRothEA/VIPER 转录因子活性 | dorothea, viper, limma；前两者需额外安装，默认安装脚本未包含 |
| `RUN_TME` | 肿瘤微环境去卷积（ESTIMATE / IOBR / ssGSEA)，输出到 `4-TME/` | 按子开关需要 IOBR、estimate、GSVA；小鼠默认使用本地 babelgene |
| `RUN_REVERSAL` | 三组 normal/disease/intervention 表达逆转候选筛选 | `REVERSAL_ANALYSES` 中的三组定义和三个方向正确的 `COMPARISONS` |
| `RUN_REVERSAL_DPM` | 使用 ActivePathways/DPM 做无单比较硬阈值的方向性逆转排序 | 项目安装脚本或 `environment/renv.lock` 中的 ActivePathways、同一组逆转定义和三个方向正确的 `COMPARISONS` |
| `RUN_COMPARECLUSTER` | 每个阈值执行适用的 compareCluster 富集比较 | 至少两个适用基因集合 |
| `EXPORT_EXCEL` | 导出多阈值 DEG 到 `1-DEG/DEG_results.xlsx` | openxlsx |
| `GENERATE_HTML_REPORT` | 渲染统一 HTML 报告 | quarto CLI 或 rmarkdown |

`THRESHOLD_GRID` 的每一行都会驱动 DEG 表、火山图、topDEG 热图、ORA
all/up/down、常规富集图、主题图、已启用的 compareCluster 和适用的交集图。
`DEFAULT_THRESHOLD` 决定优先展示，不限制执行范围。`p_column = "pvalue"`
层保持探索性解释，但同样完整执行。没有 DEG/富集条目时保留空表和状态；
接口调用失败单独记录为失败。QC、模型、全基因统计与全排序 GSEA 不按
筛选阈值重复执行。

### 三组表达逆转分析

为正常组、疾病组和干预组设置 `RUN_REVERSAL <- TRUE`，并定义一个或多个
`REVERSAL_ANALYSES`。

```r
COMPARISONS <- list(
  c("Disease_vs_Normal",       "Disease",      "Normal"),
  c("Intervention_vs_Disease", "Intervention", "Disease"),
  c("Intervention_vs_Normal",  "Intervention", "Normal")
)
REVERSAL_ANALYSES <- list(
  list(name = "intervention_rescue", normal = "Normal",
       disease = "Disease", intervention = "Intervention")
)
```

每个阈值都会写入 `1-DEG/reversal/<analysis>/<threshold>/`，并在
`3-Visualization/<threshold>/Reversal/<analysis>/` 生成四象限图和候选热图。
候选基于疾病效应与干预效应的相反方向及两项阈值筛选。
`REVERSAL_NORMALIZATION_MARGIN` 可提供预先设定的 log2FC 界值，用于标记
`near_normal_estimate`。交集筛选属于候选证据，不能单独证明等价或机制。

### ActivePathways/DPM 无硬阈值逆转分析

设置 `RUN_REVERSAL_DPM <- TRUE` 后，General 会在同一个 `overlap` 阶段调用
ActivePathways 的 DPM 方法。DPM 使用 `Disease vs Normal` 和
`Intervention vs Disease` 的原始 DESeq2 `pvalue` 及 log2FC，约束向量固定为
`c(1, -1)`，表示两个效应应当方向相反。单比较的 P 值和 LFC 不设筛选阈值，合并后的 P 值再做 BH 校正。候选视图使用
`REVERSAL_DPM_PADJ_CUTOFF` 和方向一致性，完整排序表会保留所有可用基因。

```r
RUN_REVERSAL_DPM <- TRUE
REVERSAL_DPM_PADJ_CUTOFF <- 0.05
```

结果写入 `1-DEG/reversal_dpm/<analysis>/`，并在
`3-Visualization/Reversal/<analysis>/` 生成 DPM 四象限图。ActivePathways
已纳入项目安装脚本和 `environment/renv.lock`。运行开关打开而旧环境缺少
依赖时，流程会明确失败。

### 稳定 ID、symbol 展示和多集合富集

`FEATURE_ID_COL` 是进入 DESeq2 的唯一稳定键；`FEATURE_ID_TYPE` 明确该键是
`symbol`、`ensembl`、`entrez` 还是其他类型；`FEATURE_SYMBOL_COL` 只负责
图、GSVA 和富集标签。这些字段不会互相覆盖。全基因 DEG 表同时保留
`feature_id`、`gene_symbol`、`entrez_id` 和映射状态；同一 symbol 对应多个
feature 时，只在模型拟合后的 VST 展示矩阵中按平均表达选择代表项。若 counts
第一列本身就是 symbol，设置 `FEATURE_ID_TYPE <- "symbol"`（默认值）；若为
Ensembl ID，必须设置 `FEATURE_ID_TYPE <- "ensembl"` 并提供 symbol 注释列或文件。

需要 GO、Reactome、KEGG、Hallmark 等同批分析时，在项目 config 中声明命名的
`ENRICHMENT_COLLECTIONS`。每项提供冻结的 Entrez TERM2GENE/GSON/RDS 参考及
版本；`type` 为 `GO`、`KEGG` 或 `CUSTOM`。这会生成完整的
`ORA_collection_status.csv`（阈值×比较×集合×all/up/down）和
`GSEA_collection_status.csv`（比较×集合），并把参考快照及校验和写入 run。
保持 `ENRICHMENT_COLLECTIONS <- NULL` 时继续使用原 GO/KEGG 分支。

**TME 特别注意**：去卷积用 TPM，不能从 VST 还原。`RUN_TME=TRUE` 会重新读取全量原输入，保留最终纳入的样本，先用全部特征及匹配长度计算 TPM，再做 symbol/同源映射；DEG 和 biotype 过滤不再改变 TPM 分母。`TME_GENE_ID_COLUMN` 可指定唯一稳定 ID，默认优先 `gene_id/Geneid`，否则用 `GENE_NAME_COL`：
- 有长度列 → 设 `TME_GENE_LENGTH_COLUMN <- "gene_length"`;
- 优先使用与计数注释一致的外显子/feature 长度（如 featureCounts `Length`），不能把包含内含子的整个基因跨度直接当作同等长度。
- 默认要求 featureCounts `Length` 或显式指定的同等字段；指定字段缺失直接停止。
  仅在起止坐标就是完整被计数区间时，明确设置
  `TME_ALLOW_INTERVAL_LENGTH <- TRUE` 和 `TME_GENE_LENGTH_COLUMN <- NULL`。
  普通 gene genomic span 不能使用此开关来替代 exon/feature 长度。
- General 与专题 TME 现在共享映射流程：优先原表 symbol 注释，必要时做本物种 Ensembl→symbol；小鼠默认用本地 babelgene 转人源直系同源。IOBR 仍须验证方法参考缓存。
- 显式设置 `TME_ORTHOLOG_CACHE` 可继续使用旧 biomaRt/缓存路径；缺失映射可能联网，失败时缓存降级会警告。固定此选择及缓存版本，避免两次分析使用不同映射来源。
- General runner 默认 IOBR 方法为 `estimate/cibersort/epic/mcpcounter`；`xcell` 需要在线 biomaRt，只有在网络和参考库已验证时才显式加入。
- 子开关 `RUN_TME_ESTIMATE` / `RUN_TME_IOBR` / `RUN_TME_SSGSEA` 可分别控制三个方法。
- 导出的 `TME_gene_mapping.csv`、`TME_input_coverage.csv` 与 `ssGSEA_signature_coverage.csv` 记录转换来源和覆盖度。当前 ssGSEA 使用 `ssgseaParam()`；旧 v0.11.0 的同名结果实际为 GSVA，需新建 run 重算。General 不含本地 native CIBERSORT，需要人/鼠本地参考分支时使用专题 TME。
- ssGSEA 默认签名已改为出版商原始 Charoentong 2017 Table S6 的 28 组、782 基因，
  来源和校验和随 `RNAseq_lib/resources/` 分发。旧内置 marker panel 不等于原表，
  迁移需要新建 run 重算依赖分数及比较，不能混用旧分数和新参考名称。

TF 的效应阈值为 `TF_ACTIVITY_DIFF_CUTOFF`，单位是 VIPER NES 差值，
不是 log2 fold change；旧 `TF_LFC_CUTOFF` 兼容读取并发出弃用提示。
DEG 中 P/FDR 检验再加观测 fold-change 筛选是一种候选基因规则，
不等同于对最小生物学效应阈值的正式假设检验。

每个阶段运行前后都会校验输入、配置、后端和参考；任一改变必须创建新 run。
报告必须等待全部相关阶段完成或明确跳过。版本固定与验证范围见
[环境记录](../../environment/README.md)和[科学修复验收](../../references/SCIENTIFIC_REPAIR_2026-09-17.md)。

HTML 报告的项目说明不要写进共享模板或已生成 HTML。首次运行时设 `SCAFFOLD_REPORT_INTERPRETATION <- TRUE`，再编辑 `report_interpretation/<section>.md`；这些文件会在重渲染时保留并嵌入相应章节。用 backend 中 `tools/render_report.R` 的绝对路径独立重渲染，并显式传入 `--primary-threshold=<实际默认层>`；工具默认 standard。完成 `report_review_checklist.csv` 后加 `--publish` 才能通过本地发布门禁，此选项不会部署到网上。

## 局部重算与结果导出

通过 `derive_general_workflow(run_dir, output_dir, overrides = list(...))`
创建派生运行。例如换 `KEY_GENES` 只重算选定基因；换 `custom_gene_sets`
重算相应评分和基因集图；换阈值重新生成完整阈值相关下游，复用原始模型
和全排序 GSEA。所有统计继续继承比较、配对和检验参数。

CLI 使用项目自己的 `overrides.R`，其中声明 `overrides <- list(...)`：

```bash
Rscript /path/to/backend/templates/General/visualize_results.R \
  /path/to/project/analysis/runs/primary \
  /path/to/project/analysis/runs/key_genes_review \
  /path/to/project/workflows/bulk-rnaseq/config/overrides.R

Rscript /path/to/backend/tools/export_results.R \
  /path/to/project/analysis/runs/primary /path/to/project/results \
  /path/to/project/analysis/runs/key_genes_review
```

不需要派生时，导出命令只传原始 run 和交付目录两个参数。目标目录可以
不存在、为空，或仅含项目初始化创建的普通 `README.md`；该文件逐字节保留，
并在新导航中链接。其他非空目录拒绝覆盖。导出器核对父状态校验和，替换重算阶段的全部旧产物，避免
零结果或删去阈值后仍交付旧图。原始 HTML/Rmd 和模型缓存不直接放进分享包，
导航由导出器重新生成；项目叙述报告应另外完成内容和资源验收。

`describe_results(run_dir, derivative_dir = NULL)` 提供只读的有效成果清单，
与导出器使用同一套父/派生运行验收。可给导出命令增加 `--layout layout.tsv`，
该 TSV 的三列为 `source_run_id`、`source_path`、`path`；最后一列是自定义
交付相对路径，例如 `主要比较/差异表达.pdf`。未列出的文件保持默认位置，
来源记录保持完整，不触发任何统计重算。R 接口对应 `export_results(..., layout = layout)`。

`workflow_status.csv` 记录全部阶段；ORA/GSEA 分别使用 legacy job status 或
collection status 表记录每个任务。失败、
未完成或缺少必要状态时不能导出为完成交付；`empty`、`not_applicable`、
`disabled` 保留真实含义。运行成功不替代科学审阅。旧 run 没有新状态记录时，
不能补造状态以绕过验收。

## 批量跑多个项目

每个项目分别使用 [BEST_PRACTICES](../../BEST_PRACTICES.md#1--reproducible-run)
中的新目录执行模式，并保存各自日志与退出状态。并行调度必须逐任务汇总
失败，不能仅凭后台任务已结束就宣布全部成功；随后检查必要产物和跳过的步骤。

## notebook 中的审阅

可以从第一步就使用 `RNAseq_General.ipynb`，逐阶段查看 `wf$data` 和输出。
`RNAseq_General_RunReview` 保留为可选兼容/审阅工具，不要求每个项目额外
创建第二本 notebook。常规补图、阈值展开、局部重算和结果打包使用共享接口；
只有研究特有的新对比或新方法才增加项目实现。
同名 `.R` 是该复查 notebook 的 Jupytext 文本表示，保留在 `notebooks/` 便于同步和测试，
不是额外 runner；见[文件职责说明](../../notebooks/README.md)。

`1-DEG/vsd_matrix.csv`、`colData.csv` 及保存对象仍可供 WGCNA、TimeCourse
等下游使用；TME 则需要原始 counts 与长度计算的 TPM，不能使用 VST 替代。
