# 分析配置参数速查表 (Parameter Reference)

本文件以 `templates/<Topic>/config.R` 为配置来源。General notebook 与 CLI
共用项目配置及 14 阶段实现，均可完成正式运行，见
[General 工作流合同](GENERAL_WORKFLOW.md)。其他五类专题 notebook/runner
尚未统一，应按对应 config、实际保存对象和输出核对差异。

General 在阶段完成后保存有效配置至 `0-Config/analysis_config_used.R`。
实际模型仍应查 `Analysis_summary.txt` / 保存对象，最终样本查 `colData.csv`
和 QC；专题模板的启动快照可能早于配对公式、时间顺序等推断，不将初始值
等同于最终拟合值。

## General 共享配置（notebook / CLI）

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `SPECIES` | character | `"mouse"` | `"mouse"` 或 `"human"`，决定 org.Mm.eg.db / org.Hs.eg.db |
| `HANDOFF_FILE` | character/NULL | `NULL` | General 可选的 [v1 交接包清单](../templates/General/README.md#general-handoff)，绝对路径或相对 RUN_DIR 的路径。验证后由包指定 counts、样本表和 feature 注释。物种、比较及设计由项目确认 |
| `INPUT_FILE` | character | `"./0-Data/...tsv"` | 原始 count 矩阵路径 |
| `INPUT_FORMAT` | character | `"tsv"` | `"tsv"` / `"csv"` / `"excel"` |
| `GENE_NAME_COL` | character | `"gene_name"` | 兼容字段；`FEATURE_ID_COL=NULL` 时作为稳定特征键 |
| `FEATURE_ID_COL` | character/NULL | `NULL` | DESeq2 模型使用的唯一稳定 ID 列；NULL 继承 `GENE_NAME_COL` |
| `FEATURE_ID_TYPE` | character | `"symbol"` | 稳定键类型：`symbol`、`ensembl`、`entrez` 或 `other`；控制无独立注释列时的安全回退 |
| `FEATURE_SYMBOL_COL` | character/NULL | `NULL` | 图、GSVA 与富集使用的 gene symbol 列；不会替换模型 ID |
| `FEATURE_ENTREZ_COL` | character/NULL | `NULL` | 可选冻结 Entrez 注释列 |
| `FEATURE_ANNOTATION_FILE` | path/NULL | `NULL` | 可选独立注释表，按 `FEATURE_ID_COL` 与 counts 对齐 |
| `BIOTYPE_COL` | character/NULL | `"gene_biotype"` | 基因类型列名，NULL 表示不过滤 |
| `BIOTYPE_FILTER` | character | `"protein_coding"` | 保留的基因类型 |
| `SAMPLE_NAMES` | character vector | — | 样本名，必须与 count 列名一致 |
| `GROUPS` | character vector | — | 每个样本所属分组 |
| `GROUP_LEVELS` | character vector | — | 分组水平（控制顺序和参考组） |
| `BATCH_VECTOR` | character vector/NULL | `NULL` | 批次向量，用于批次效应诊断；若提供但 `DESIGN_FORMULA` 未含 `batch` 会 warning |
| `PAIR_ID` | character vector/NULL | `NULL` | 配对 ID，设置后自动改为配对设计公式 |
| `SAMPLE_EXCLUDE` | character vector | `character(0)` | 要排除的样本名 |
| `COMPARISONS` | list of 3-element vectors | — | 每个比较：`c(name, treatment, control)` |
| `THRESHOLD_GRID` | data.frame | strict/standard/loose | 完整阈值网格，必须含 `name/p_cutoff/log2fc`，名称唯一且适合文件路径；可选 `p_column` 指定 `padj` 或探索用 `pvalue`。每层执行适用 DEG/ORA/交集及可视化 |
| `DEFAULT_THRESHOLD` | character | `"standard"` | 优先展示阈值名，必须在网格内；不限制其他层的执行 |
| `DEG_PVALUE_COLUMN` | character | `"padj"` | 用于 DEG 判断的 P 值列 |
| `DEFAULT_DEG_PVALUE_COLUMN` | character | 由默认阈值解析 | 默认层实际使用的 P 值列；由该行 `p_column` 覆盖，否则继承 `DEG_PVALUE_COLUMN` |
| `DEG_LFC_COLUMN` | character | `"log2FoldChange_raw"` | 用于 DEG 判断的 LFC 列；可改为 shrunken 做更保守展示 |
| `GSEA_RANK_COLUMN` | character | `"stat"` | GSEA 排序列 |
| `DESEQ_ALPHA` | numeric | `0.1` | DESeq2 结果提取的固定 independent-filtering alpha，不从 `THRESHOLD_GRID` 最大 P 阈值推导；改变此模型结果参数需新建完整分析 |
| `ANALYSIS_SEED` | integer | `123L` | 分析随机种子 |
| `PAIRWISE_TEST_METHOD` | character | `"t.test"` | GSVA/选定基因比较使用的方法；继承 `COMPARISONS` 与配对信息 |
| `PAIRWISE_P_ADJUST_METHOD` | character | `"BH"` | GSVA/单基因两两比较图的 P 值校正方法 |
| `MIN_COUNT` | numeric | `10` | 低表达过滤阈值 |
| `DESIGN_FORMULA` | formula | `~ condition` | General 提供 `pair_id` 后自动添加个体固定效应，保留显式指定的其他项。必须满秩且有残差自由度 |
| `INTERACTION_FACTOR` | character/NULL | `NULL` | General 的单一分类修饰因子，如 `arm`，与公式 `~ condition * arm` 配套 |
| `INTERACTION_CONTRASTS` | list | `list()` | 每个比较名指定一个水平的 +1 或两个水平的 +1/−1 权重，见[交互示例](PRODUCTION_GENERAL.md) |
| `RUN_INTERACTION_LRT` | logical | `FALSE` | 另存 `1-DEG/interaction_LRT.csv`，对所有交互列作整体检验，方向来自另行指定的 Wald 对比 |
| `RUN_TF_ANALYSIS` | logical | `FALSE` | 是否运行 DoRothEA/VIPER TF 活性分析 |
| `TF_P_CUTOFF` | numeric | `0.05` | TF 活性结果 `adj.P.Val` 的独立筛选阈值，不随 DEG 网格或默认层变化 |
| `TF_LFC_CUTOFF` | numeric | `1.0` | TF 活性结果绝对 `logFC` 的独立筛选阈值，不沿用 DEG 默认层 LFC |
| `RUN_ORA` | logical | `TRUE` | 执行完整阈值 ORA；关闭时记录 disabled |
| `RUN_GSEA` | logical | `TRUE` | 执行全排序 GSEA，每个比较计算一次，不按 DEG 阈值重复 |
| `RUN_GSVA` | logical | `TRUE` | 执行自定义基因集 GSVA；基因集固定时跨阈值共享 |
| `RUN_KEGG` | logical | `TRUE` | 同时控制 ORA/GSEA 中的 KEGG；关闭为明确 disabled，调用失败不是空结果 |
| `RUN_REVERSAL` | logical | `FALSE` | 在 `overlap` 阶段执行三组 normal/disease/intervention 表达逆转分析 |
| `REVERSAL_ANALYSES` | list | `list()` | 每项含 `name`、`normal`、`disease`、`intervention`，自动定位三个方向正确的 `COMPARISONS` |
| `REVERSAL_NORMALIZATION_MARGIN` | numeric/NULL | `NULL` | `Intervention vs Normal` 的 log2FC 预设界值。落在界值内的候选标记为 `near_normal_estimate` |
| `RUN_REVERSAL_DPM` | logical | `FALSE` | 在 `overlap` 阶段调用 ActivePathways DPM，对每个逆转三组定义生成无单比较硬阈值的方向性排序 |
| `REVERSAL_DPM_PADJ_CUTOFF` | numeric | `0.05` | DPM 合并 P 值经 BH 校正后的候选展示阈值；不参与单比较筛选，完整排序表始终保留 |
| `GO_REFERENCE` | table/list/GSON/path/NULL | `NULL` | 冻结 Entrez 基因集参考；NULL 使用本地 OrgDb。具体格式见下文 |
| `KEGG_REFERENCE` | table/list/GSON/path/NULL | `NULL` | 冻结 Entrez 基因集参考；NULL 使用在线 KEGG，未捕获参考时不具备完整重复判定条件 |
| `ENRICHMENT_COLLECTIONS` | named list/NULL | `NULL` | GO/KEGG/CUSTOM 集合注册表；非 NULL 时驱动多集合 ORA/GSEA 并输出完整任务网格 |
| `ORA_UNIVERSE_MODE` | character | `"eligible_tested"` | `eligible_tested` 按比较和阈值使用有限 P/FDR 的可映射基因；`fixed` 使用过滤后的表达背景 |
| `GROUP_COLORS` | named character vector/NULL | `NULL` | 必须命名覆盖全部 `GROUP_LEVELS`；NULL 自动生成。派生变更重绘常规 DEG、选定/自定义基因和 GSVA 图，复用原 GSVA scores；不扩展至 TME 配色 |
| `RUN_COMPARECLUSTER` | logical | `TRUE` | 每个阈值从已保存 ORA 结果生成多比较视图，至少两个适用比较 |
| `EXPORT_EXCEL` | logical | `TRUE` | 是否输出 `1-DEG/DEG_results.xlsx` |
| `GENERATE_HTML_REPORT` | logical | `TRUE` | 是否渲染统一 HTML 报告 `RNAseq_report.html`（无 quarto CLI 时自动回退 rmarkdown 渲染 `.Rmd` 双胞胎模板） |
| `REPORT_TITLE` | character | `"RNA-seq Analysis Report"` | HTML 报告标题 |
| `SCAFFOLD_REPORT_INTERPRETATION` | logical | `FALSE` | 首次需要项目说明时设为 TRUE，创建不覆盖的 `report_interpretation/<section>.md` 注释骨架 |

`p_column = "pvalue"` 的层只用于假设生成，不能作为项目主结论阈值；相应 ORA 必须由 adjusted-P 层或 GSEA/GSVA 等等级证据确认。

全基因表 `1-DEG/all_genes/` 只写一次；阈值目录的 `DEG_results_*.csv`
是过滤后的 DEG，`1-DEG/marked/<threshold>/` 保存带该层标记的全基因表。
空 DEG/富集结果保留表头和原因。增加或修改筛选层通过派生流程重算下游，
不改变固定的 `DESEQ_ALPHA`、TF 阈值或全排序 GSEA。

表达逆转分析使用同一份 DESeq2 拟合结果。它要求配置的每个三组定义都能
定位 `Disease vs Normal`、`Intervention vs Disease` 和
`Intervention vs Normal` 三个比较，并按每个 `THRESHOLD_GRID` 层写入
`1-DEG/reversal/<analysis>/<threshold>/` 和
`3-Visualization/<threshold>/Reversal/<analysis>/`。双比较交集用于候选筛选，
`rescue_fraction` 和干预对正常的效应量用于恢复程度描述。`near_normal_estimate`
需要明确设置 `REVERSAL_NORMALIZATION_MARGIN`，不能由不显著结果自动推导。

启用 `RUN_REVERSAL_DPM` 时，项目安装脚本和 `environment/renv.lock` 会提供
ActivePathways。旧环境应先恢复 lock 或单独安装该包。DPM 只合并
`Disease vs Normal` 与 `Intervention vs Disease` 两个有方向的比较，输入为
原始 DESeq2 `pvalue` 和 log2FC，固定约束向量为 `c(1, -1)`。DPM 不使用
`padj` 或单比较 LFC 硬阈值；`REVERSAL_DPM_PADJ_CUTOFF` 只控制候选视图。
`Intervention vs Normal` 仍用于恢复程度描述。DPM 排名和候选集合不能单独
证明等价、完全恢复或作用机制。

冻结参考可用两列 `TERM2GENE` data.frame、CSV/TSV 路径、GSON 对象，或
`list(TERM2GENE = ..., TERM2NAME = ...)`；也可提供包含这些对象的 RDS。
前两列分别表示 term ID 与 Entrez gene ID；`TERM2NAME` 前两列是 term ID
和名称。冻结 GO BP/CC/MF 分支时可加 `TERM2NAME$ONTOLOGY`，未知 GO ID
缺少分支信息会报错。保留参考来源、版本和校验和，不以“文件存在”代替
物种和 ID 类型校验。

`PAIR_ID` 与 `BATCH_VECTOR` 同时设置不代表模型同时调整了两者；以实际拟合的
design 为准。需要配对加批次或交互项时，应单独审查项目模型。

## Limma_Voom runner

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `INPUT_FILE` / `INPUT_FORMAT` | — | — | 同 General |
| `SAMPLE_NAMES` / `GROUPS` / `GROUP_LEVELS` | — | — | 同 General |
| `SPECIES` | character | `"human"` | `"human"` 或 `"mouse"`；决定富集分析使用的 org.db 和 KEGG organism code |
| `BATCH_VECTOR` | character vector/NULL | `NULL` | 批次协变量，加入 limma 设计矩阵；`removeBatchEffect` 仅用于可视化，不替代模型调整 |
| `COMPARISONS` | list | — | 同 General |
| `DEG_PADJ_CUTOFF` | numeric | `0.05` | DEG 阈值 |
| `DEG_LFC_CUTOFF` | numeric | `0.5` | DEG log2FC 阈值 |
| `MIN_COUNT` | numeric | `10` | 同时用于 edgeR `filterByExpr(min.count)` 和附加过滤的原始 count 阈值 |
| `MIN_SAMPLE_FRAC` | numeric | `0.5` | `[0,1]`：原始 count ≥ `MIN_COUNT` 的样本须达到 `ceiling(比例 × 总样本数)`，且通过 edgeR 过滤；`0` 仅使用 edgeR 组别感知过滤，复现旧版忽略此参数时的行为。修复会改变过滤结果；不平衡分组需避免误删小组特异基因 |

## TimeCourse runner

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `EXPR_FILE` | character | `"./1-DEG/vsd_matrix.csv"` | VST 表达矩阵，用于 Mfuzz |
| `META_FILE` | character | `"./1-DEG/colData.csv"` | 样本元数据，含 time / condition |
| `GENE_COLUMN` | character/NULL | `NULL` | 基因名列名；NULL 使用行名/第一列 |
| `SAMPLE_COLUMN` | character | `"sample"` | 样本名列 |
| `TIME_COLUMN` | character | `"time"` | 时间列名 |
| `GROUP_COLUMN` | character/NULL | `"condition"` | 分组列名，可选 |
| `TIME_LEVELS` | character vector/NULL | `NULL` | 时间水平顺序 |
| `RAW_COUNTS_FILE` | character | `"./0-Data/raw_counts.tsv"` | 原始 count 矩阵，用于 Section 6 |
| `COUNT_META_FILE` | character | `"./0-Data/metadata.csv"` | 原始 count 的样本元数据 |
| `SUBJECT_COL` | character/NULL | `NULL` | 受试者 ID，用于配对设计 |
| `RUN_TIMEPOINT_DEG` | logical | `TRUE` | 是否运行时间点 vs baseline DEG |
| `BASELINE_TIME` | character/NULL | `NULL` | 基线时间点，NULL 取 TIME_LEVELS 第一个 |
| `MFUZZ_N_CLUSTERS` | numeric | `5` | Mfuzz 聚类数 |
| `MFUZZ_MIN_ACORE` | numeric | `0.7` | Mfuzz core gene 阈值 |

## TCGA_GEO runner

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `DOWNLOAD_FROM_GDC` | logical | `FALSE` | 是否从 TCGA GDC 下载；生产 config 默认本地离线模式 |
| `DOWNLOAD_FROM_GEO` | logical | `FALSE` | 是否从 GEO 下载 SeriesMatrix |
| `GEO_ACCESSION` | character | `"GSE12345"` | GEO accession |
| `TCGA_PROJECT` | character | `"TCGA-STAD"` | TCGA project ID |
| `GDC_COUNTS_ASSAY` | character/NULL | `NULL` | GDC SummarizedExperiment 中 count assay 名称；NULL 自动检测 |
| `GDC_TPM_ASSAY` | character/NULL | `NULL` | GDC SummarizedExperiment 中 TPM assay 名称；NULL 自动检测 |
| `LOCAL_COUNTS_FILE` / `LOCAL_TPM_FILE` / `LOCAL_CLINICAL_FILE` | character | — | 本地文件模式 |
| `LOCAL_GENE_COLUMN` | character/NULL | `NULL` | 本地矩阵的基因 ID 列；数值型 Entrez ID 必须显式填写 |
| `GENE_ID_MAP_FILE` | character/NULL | `NULL` | TCGA ENSEMBL→symbol 映射文件，NULL 自动从 SE 提取 |
| `GENES_FOR_SURVIVAL` | character vector | `c("MKI67")` | 做 KM/Cox 的基因 |
| `CLINICAL_VARS_FOR_KM` | character vector | `c("ajcc_pathologic_stage")` | 临床变量 KM，连续变量自动二分组 |
| `TIME_UNIT` | character | `"month"` | 生存时间单位 |

## TME runner

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `INPUT_MODE` | character | `"raw_counts"` | 推荐默认；`expression` 仅用于已有 TPM/log2(TPM+1) |
| `RAW_COUNTS_FILE` | character | `"./0-Data/featureCounts_merged_count.annot.tsv"` | 原始整数 count 表；默认输入 |
| `RAW_COUNTS_FORMAT` | character | `"tsv"` | `tsv`、`csv` 或 `excel` |
| `EXPR_FILE` | character | `"./0-Data/TPM_matrix.csv"` | 仅在 expression 模式使用；不能提供 VST/rlog |
| `EXPR_UNIT` | character | `"tpm"` | `tpm` 或 `log2_tpm`；必须显式声明 |
| `META_FILE` | character | `"./1-DEG/colData.csv"` | 元数据 |
| `GENE_COLUMN` | character/NULL | `"gene_id"` | TPM 计算优先使用唯一稳定 ID；Ensembl ID 后续转 symbol；数值型 ID 必须显式指定列名 |
| `GENE_LENGTH_COLUMN` | character/NULL | `NULL` | raw count 表中基因长度列名（bp 或 kb，由 `GENE_LENGTH_UNIT` 控制） |
| `GENE_LENGTH_UNIT` | character | `"bp"` | `"bp"` 或 `"kb"` |
| `GENE_START_COL` / `GENE_END_COL` | character | `"gene_start"` / `"gene_end"` | 若未提供 `GENE_LENGTH_COLUMN`，则用起止坐标计算长度 |
| `SAMPLE_COLUMN` | character | `"sample"` | 样本名列 |
| `GROUP_COLUMN` | character | `"condition"` | 分组列 |
| `GROUP_LEVELS` | character vector/NULL | `NULL` | 分组水平顺序 |
| `SPECIES` | character | `"human"` | `"human"` 或 `"mouse"`；native 小鼠 CIBERSORT 保留 MGI，人参考 ESTIMATE/IOBR/免疫 ssGSEA 另用 HGNC ortholog 分支 |
| `GROUP_COLORS` | named character vector/NULL | `NULL` | 自定义分组颜色；NULL 时自动生成 |
| `RUN_ESTIMATE` | logical | `TRUE` | 是否运行 native ESTIMATE |
| `RUN_IOBR` | logical | `FALSE` | 是否运行 IOBR；首次运行可能下载方法参考数据，离线生产运行前需先完成缓存预检 |
| `IOBR_METHODS` | character vector | `c("estimate", "cibersort", "epic", "xcell")` | 要运行的 IOBR 方法 |
| `IOBR_PERM` | numeric | `1000` | CIBERSORT permutation 次数 |
| `IOBR_ARRAYS` | logical | `FALSE` | RNA-seq 设为 FALSE；microarray 设为 TRUE |
| `RUN_CIBERSORT` | logical | `FALSE` | 是否运行 native CIBERSORT（项目已内置 `references/CIBERSORT/` 资源） |
| `CIBERSORT_SCRIPT` | character | `NULL`（自动定位） | native CIBERSORT 脚本路径；`NULL` 时从项目 git 根目录自动定位 `references/CIBERSORT/CIBERSORT.R` |
| `CIBERSORT_SIGNATURE` | character | `NULL`（自动定位） | CIBERSORT signature 文件路径；`NULL` 时按 `SPECIES` 自动选择 `LM22.txt`（human）或 `cibersort_mouse_22.csv`（mouse） |
| `CIBERSORT_PERM` | numeric | `1000` | native CIBERSORT permutation 次数；0 时不估计 P 值，导出 NA；IOBR 次数独立配置 |
| `CIBERSORT_QN` | logical | `FALSE` | RNA-seq 关闭分位数归一化；microarray 通常设为 TRUE |
| `RUN_CIBERSORT_COMPARISON` | logical | `TRUE` | 仅 human、两个 CIBERSORT 均成功且实际参考矩阵/QN 一致时生成对比表和 PDF（输出到 `OUTDIR/4-TME`）；mouse 不做自动等价比较 |

### 各 TME 方法输入要求

| 方法 | 需要的输入 | 备注 |
|------|-----------|------|
| ESTIMATE (native) | 非 log 归一化表达；行名 = HGNC symbol | 与人类基质/免疫 signature 取交集 |
| CIBERSORT (native) | 非 log 归一化表达；行名 = HGNC symbol（human）或 MGI symbol（mouse） | 内置 `LM22.txt` 为人类 reference；`cibersort_mouse_22.csv` 为小鼠 reference，可直接配合小鼠基因符号使用 |
| IOBR `estimate` | 非 log TPM-like；行名 = HGNC symbol | 包装自 ESTIMATE |
| IOBR `cibersort` | 非 log TPM-like；行名 = HGNC symbol | RNA-seq 设 `arrays = FALSE`；小鼠数据需先经 `prepare_tme_expression(species="mouse")` 转换为 HGNC symbol |
| IOBR `epic` | 非 log TPM-like；行名 = HGNC symbol | 输出细胞比例，总和 ≤ 1 |
| IOBR `xcell` | 非 log TPM-like；行名 = HGNC symbol | 输出富集分数，非比例 |
| ssGSEA | log 或非 log 均可；行名与 signature 匹配 | 内置免疫 signature 为人类基因符号 |

## WGCNA runner

| 参数名 | 类型 | 默认值 | 说明 |
|--------|------|--------|------|
| `EXPR_FILE` / `TRAIT_FILE` | character | — | 标准化表达矩阵与样本性状表 |
| `GENE_COLUMN` / `SAMPLE_COLUMN` | character/NULL | `NULL` / `"sample"` | 基因列与样本 ID 列 |
| `MIN_MAD_QUANTILE` | numeric | `0.5` | 保留 MAD 不低于该分位数的高变基因 |
| `NETWORK_TYPE` | character | `"signed"` | `signed`、`unsigned` 或 `signed hybrid` |
| `POWER_VECTOR` | numeric vector | `c(1:10, seq(12, 30, 2))` | 软阈值候选幂 |
| `SOFT_POWER` | numeric/NULL | `NULL` | 手工固定软阈值；NULL 时自动选择并要求人工检查 |
| `MIN_MODULE_SIZE` | numeric | `30` | 最小模块大小 |
| `MERGE_CUT_HEIGHT` | numeric | `0.25` | 模块合并高度 |
| `TARGET_MODULES` | character vector/NULL | `NULL` | 限制 hub gene 导出的模块；NULL 为全部非 grey 模块 |

## 通用注意事项

1. **样本名必须完全匹配**：`SAMPLE_NAMES` 或 metadata 中的 sample 列必须与 count 矩阵列名一致（包括大小写）。
2. **GROUP_LEVELS 顺序**：第一个水平通常作为对照组/参考组，影响 DESeq2 / limma 的结果方向。
3. **比较方向**：每个 `COMPARISONS` 条目格式为 `c("name", "treatment", "control")`，结果表示 treatment vs control。
4. **Excel 导出**：依赖 `openxlsx`，已通过 `install_dependencies.R` 安装。

## 所有 runner 的生命周期参数

| 参数 | 默认值 | 说明 |
|---|---|---|
| `RUN_ROLE` | `"candidate"` | `candidate`、`canonical`、`sensitivity`、`repro_check` 或 `superseded`；不改变统计模型 |
| `PARENT_RUN_ID` | `NA_character_` | sensitivity/replacement run 的来源 run_id |
| `RUN_CHANGE_NOTE` | `""` | 与 parent 相比的唯一、简短变更原因 |
| `RUN_RETENTION` | `"full"` | `full`、`slim` 或 `metadata_only`；模板仅记录，不自动清理 |

所有生产 runner 在完成时写 `run_manifest.csv`、`run_inputs.csv` 和
`run_runtime.csv`。使用 `Rscript tools/build_run_registry.R analysis/runs` 汇总。
`duplicate_of` 仅标记完整 schema-v2 输入、分析、代码和运行环境签名相同的候选；
缺失校验和、未留存的在线参考、旧版清单均不参与分组，不能据此自动删除。
