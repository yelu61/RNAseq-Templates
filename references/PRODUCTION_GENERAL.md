# General 锁定执行与交互设计

这是当前开发版的可选接口。常规 Notebook 和 CLI 仍可直接运行。
分析仓负责建模和生成原始结果，独立的 `bulk-rnaseq-analysis` 负责核对来源、
复验输入、调度及本地交付。双端测序的上游实现仍属于 Upstream-Pipelines。

## 先确认输入

| 收到的材料 | 处理方式 |
|---|---|
| 已知物种和文库信息的双端 bulk FASTQ | 审核参考、链方向、样本映射和 QC，先运行上游，交接完整的 [v1 包](GENERAL_WORKFLOW.md#bulk-rnaseq-handoff-v1) |
| 他人提供的基因级 raw counts 和样本表 | 可直接从 General 开始。记录原始文件、定量方法、参考与注释版本、独立单位和比较方向。没有上游记录时，将原始 reads 质量列为未核实 |
| TPM、FPKM、CPM、VST、rlog 或已取对数的矩阵 | 按实际尺度选择支持的可视化、打分或专题模块。不可直接交给 DESeq2 或 limma-voom，也不要反变换、四舍五入后冒充 counts |
| 未知尺度、分数计数或转录本定量结果 | 先核对定量来源及归一化历史。需要估计计数导入时采用有相应偏移量与长度处理能力的专门工作流 |

计数表每行一个唯一稳定 ID，每列一个样本，值为有限、非负、未归一化的整数。
整数外观无法证明原始尺度。样本表用 `sample` 和 `condition`，按名称与列一一匹配。
提供患者、批次、配对等信息。技术重复不能作为独立生物学重复。基因符号仅作注释时
可重复。计数键已经是唯一符号时可以把相同列声明为键与标签。

## 设计例子

六名独立受试者分属 A、B 两臂，各自有 C、T 两次测量。
`patient_id` 是独立单位，`pair_id` 与患者一一对应，`arm` 在同一患者内恒定。
样本表头为 `sample,condition,pair_id,patient_id,arm`。以下 R 片段同时适用于
两种输入，先在项目配置中选择一种输入方式。

```r
# 路径相对 analysis/runs/<run-id>/。也可使用绝对路径。
HANDOFF_FILE <- "../../../upstream/handoff/manifest.json"

# 若只有外部 TSV，删去上面一行，改用以下字段。
# INPUT_FILE <- "../../../data/raw/counts.tsv"
# SAMPLE_METADATA_FILE <- "../../../data/raw/samples.tsv"
# FEATURE_ID_COL <- "feature_id"
# FEATURE_ID_TYPE <- "ensembl"
# FEATURE_ANNOTATION_FILE <- "../../../data/raw/features.tsv"  # 可选
# FEATURE_SYMBOL_COL <- "gene_symbol"  # 仅在确有此列时使用
# BIOTYPE_COL <- NULL  # 没有基因类型列时关闭此项过滤

SPECIES <- "human"
GROUP_LEVELS <- c("C", "T")
COMPARISONS <- list(c("delta", "T", "C"), c("at_A", "T", "C"))
DESIGN_FORMULA <- ~ pair_id + condition * arm
INTERACTION_FACTOR <- "arm"
INTERACTION_CONTRASTS <- list(delta=c(A=1,B=-1), at_A=c(A=1))
RUN_INTERACTION_LRT <- TRUE
RUN_GSVA <- RUN_TF_ANALYSIS <- RUN_TME <- FALSE
RUN_REVERSAL <- RUN_REVERSAL_DPM <- FALSE
KEY_GENES <- character()
RUN_ORA <- RUN_GSEA <- FALSE
GENERATE_HTML_REPORT <- TRUE
THRESHOLD_GRID <- subset(THRESHOLD_GRID, name == "standard")
```

- `delta` 的 Wald 对比是 (T−C) 在 A 臂的变化减去在 B 臂的变化。正值表示 A 臂的
  log2 变化更大。两个组内比较一个显著、一个不显著，不能据此推断组间变化有差异。
- `at_A` 只估计 A 臂的 T−C。使用实际模型矩阵生成数值权重，不依赖某个默认系数。
- `interaction_LRT.csv` 检验所有交互系数是否同时为零，约简模型仅移除交互列。
  自由度为两个满秩矩阵的列数差。该检验没有单一方向，不能用其统计量冒充带符号的 log2FC。
- 独立样本的析因设计可以使用 `~ batch + condition * arm`，移除 `pair_id`。
  只需要加性设计时，保留原默认交互开关并使用 `~ batch + condition` 等公式。

只支持一个分类修饰因子与 `condition` 的交互，其余为命名加性项。
每个组合至少两个生物学重复，仍需单独判断功效。配对设计要求每位受试者每个条件恰好一次。
固定受试者截距已吸收组臂主效应，程序仅移除这一组冗余列，不估计独立的组臂基线效应。
其他混杂、缺失单元、无残差自由度、未知水平或缺少权重会停止执行。不可把连续变量随意
分箱以通过检查。混合效应、连续时间样条、多重交互、任意嵌套和不完整随访仍需其他模型。
交互模式关闭仅按主效应比较的 GSVA、单基因、TF、TME 和逆转分支。带方向的 ORA/GSEA
可针对具体 Wald 对比另行声明冻结基因集。更改设计、样本或权重需要重新拟合。

## 锁定、运行和交付

从 `bulk-rnaseq-analysis` 的 `references/locked-execution.md` 获取成套命令与
BulkAnalysisSpec。脚本需要 Python 3.11+。R 环境按[依赖说明](../environment/README.md)
单独准备。只运行来源可信且已审阅的 R 和 shell 配置。

1. 对两仓分别使用干净 Git 提交锁，或显式冻结只包含运行文件的 SHA-256 本地副本。
   外部矩阵只需要下游锁。保留锁、对应副本和实际依赖版本。本地副本不能通过 Git 下载还原。
2. 在确切版本上完成所需能力的证据绑定。规范中所有输入路径相对规范文件，R 配置路径相对
   run 目录。对齐物种、实验单位、每项比较的方向、权重、阈值及模块。执行模式需通过预检。
3. 由 skill 的 `scripts/run_general.py` 调用 `tools/locked_general.R`，调用前后复验
   证据。已有运行或结果目录禁止覆盖。查看 `provenance/bulk-rnaseq/<run-id>/general.log`
   和 `native.json`。执行失败保留诊断，修订配置后使用新 ID。
4. 在 `analysis/runs/<run-id>/` 核对原始 `RNAseq_report.html`（启用报告时）、
   `0-Config/` 中的实际样本表、设计矩阵、约简矩阵、对比权重、`locked_execution.json`
   和可选上游清单。检查 `1-DEG/all_genes/` 与可选的 `1-DEG/interaction_LRT.csv`。
5. 审计成功才把暂存结果一次移入 `results/<run-id>/`。打开便携版 `README.html`。
   原始报告中的相对链接依赖运行目录。用 `--verify-delivery` 检查搬移后的文件集合和摘要。
   若导出中断且已有未变的原始结果和审计记录，可用相同命令加 `--delivery-only` 重导出。

本地交付包含可追溯配置和样本标签，外发前审查隐私与路径。SHA-256 可检测相对清单的文件变化，
不提供发布者签名。生成登记记录不代表已外发、自动采纳或科学结论通过审核。

## 用一份真实文库验收环境

一份完整的双端文库足以检查本机从原始 FASTQ 到基因计数、交接和 General 读取的路径。
它不能检验组间差异。单样本验收和带独立重复的差异分析分别留存结果。

1. 从 Upstream-Pipelines 根目录的 `environment-bulk-osx-arm64.yml` 创建常驻
   `bulk-rnaseq` 环境。用 `micromamba run -n bulk-rnaseq` 调用上游，确保 Java 环境一致。
   采用 Bioconda Trimmomatic 0.42 且内存充足时可设 `TRIMMOMATIC_MAX_HEAP=8g`。
   单物种文库不需要 `bulk-xengsort`。按需用 `environment-xengsort.yml` 建立独立环境。
2. 用空目录只链接一对原始 FASTQ。核对双端 ID、总数、参考指纹和样本表。按文库检查
   非链限制试比对与 RSeQC 证据。选择适合该文库的链方向和接头参数。
3. 运行上游锁定启动器，复核剪切前后 FastQC、HISAT2 总体比对率、BAM 和索引、
   featureCounts 的片段分母、MultiQC 及独立回执。矩阵每列求和应等于该样本的 Assigned。
4. 切回装有 General 依赖的 R。使用冻结版本中的
   `python3 tools/bulk_handoff.py --manifest "$OUT/handoff/manifest.json"`
   验证 11 个交接成员。用 `.general_bind_handoff()`、`read_handoff_counts()`、
   `read_sample_metadata()` 和 `build_count_matrix()` 复核样本、稳定 ID、注释和总数。
   该验证只检查读取。普通 `validate_count_matrix()` 会拒绝单列矩阵。
5. 正式比较须有可估计的设计和独立生物学重复。不要拆分一份文库模拟多个重复，
   也不要为测试把一列重算计数拼进不同处理流程产生的外部矩阵。
   单样本记录不应标为完整的 General 运行、DEG、富集或自动交付成功。

### 单样本验收记录

2026-12-21，Apple Silicon，锁定上游 `dc595216fef5`，General `31fd6bb2a7dd`。
一份真实小鼠 PE150 文库从 23,595,328 对读段开始，剪切保留 98.93%，HISAT2 总体比对率
96.84%。General 从 v1 读入 54,532 个 Ensembl 基因，19,616 个非零，总计 18,180,993
个片段，与 featureCounts 的 Assigned 一致。单列矩阵按预期被默认样本数检查拦截。
未进行单样本 DESeq2、ORA、GSEA 或差异报告交付。原始两端 FastQC 重复率平均 73.94%，
序列组成和重复水平标红，不能据交接通过判定全部 QC 合格。

按稳定 ID 对照供应商同一文库时，两份矩阵的 Spearman 相关系数为 0.9861。供应商列合计
约为本次片段总数的 1.99 倍。同一 BAM 保留 `-p`、去掉 `--countReadPairs` 后，
按 read 计数的总量与供应商相差约 0.35%。供应商的具体命令未确认。
接收外部计数矩阵时需问清 read 或 fragment 口径，不能据相关性直接混合或简单除以二。

## 离线跨仓回归

从本仓库根目录运行，使用已装好核心上游工具、R/DESeq2/ashr、报告与导出依赖的环境。
传入的 `--project` 必须为空，省略时使用临时目录。无需下载研究样本或真实参考。

```bash
python3 tests/integration_locked_general.py \
  --upstream "$UPSTREAM_PIPELINES_ROOT" --skills "$HOME/.agents/skills"
```

测试构造随机参考、12 份双端 FASTQ 和已知效应，实际建索引、比对、计数和汇总 QC。
它对锁定版本执行独立参数化数值测试，再比较交接和外部矩阵两条路径的 Wald 与 LRT 文件。
还检查错误目录、陈旧配置、重复运行、交付搬移、文件损坏和免拟合重导出。
测试中的证据绑定仅供该临时合成项目使用。

### 历史合成回归的验证范围

实测环境为 macOS arm64，Python 3.11、FastQC 0.13.0、HISAT2 2.2.3、
samtools 1.25、featureCounts 2.1.1、MultiQC 1.35、R 4.6.1、DESeq2 1.52.0
和 ashr 2.2.63。上游核心工具使用独立临时环境。可参考 Upstream-Pipelines
根目录的 `environment-bulk-core-osx-arm64.yml`。下列结果只对应这次合成测试。

| 检查 | 观察到的结果 |
|---|---|
| 两个 v2 本地运行副本 | 上游 14 个文件，下游 33 个文件，缓存复验和源文件逐项摘要一致 |
| 双端 FASTQ 到基因计数 | 6 个配对单位、12 个样本、586,222 对读段、1,100 个基因，逐基因和样本计数与模拟真值一致 |
| 交互设计 | 60 个预设效应方向全部正确。交接与直接矩阵两条路径的两个 Wald 全表和一个 LRT 全表逐字节一致 |
| 仅外部矩阵和样本表 | 在未启用上游工具的环境下使用稳定 ID 运行配对加性模型，原始报告及本地导出通过校验 |
| 交付 | 三个包均通过校验。交互报告中可读到两种效应定义及 LRT。原始结果损坏时拒绝导出，恢复后重导出未改动模型 |

此处的 FASTQ 测试已指定链方向，没有开启剪切、自动链方向推断或混合物种拆分。
参考为随机生成的短序列及配套注释，无法据此判断真实全基因组的内存、磁盘和运行耗时。
交互测试只请求 QC、差异分析与报告。常规 CLI 与 Notebook 的 36 个 ORA 任务、
配对 GSVA、衍生分析和导出由独立的 `tests/integration_general_workflow.py` 回归覆盖。
