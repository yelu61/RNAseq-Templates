# 零基础上手指南 (Getting Started)

如果你会操作 Excel，就会使用这个 RNA-seq 分析模板。本指南面向**完全没有编程经验**的用户。

本页是安装与教学演示指南，演示跑通不代表真实项目的统计设计已经通过审查。
真实项目遵循 [BEST_PRACTICES.md](BEST_PRACTICES.md) 的运行与审阅流程；General
可通过 notebook 或 CLI 执行同一套阶段，详见 [共享工作流](references/GENERAL_WORKFLOW.md)，
并检查 [当前冻结审计与使用限制](references/FREEZE_AUDIT.md)。
当前维护版为 `v0.11.1`：旧版 WGCNA hub、小鼠 native CIBERSORT、TME ssGSEA
及受影响 GSEA 结果应按审计迁移说明新建 run 重算，不覆盖历史输出。

整个上手过程只有五步，先看一张图了解全貌：

```mermaid
flowchart TB
    accTitle: 零基础上手五步流程
    accDescr: 首次使用时安装 R 和项目依赖并运行演示，通过环境检查后进入每个项目的数据配置、分析运行和结果查看循环；检查失败则先查阅排错指南再重试。

    subgraph one_time ["一次性 · 环境准备"]
        direction LR
        install["1 · 安装 R 和 RStudio"]
        dependencies["2 · 安装项目依赖"]
        demo["3 · 运行演示数据"]
        install --> dependencies --> demo
    end

    check{{"Smoke test 通过？"}}
    troubleshoot["查看故障排查<br/>修复环境或依赖"]

    subgraph every_project ["每个项目 · 分析循环"]
        direction LR
        own_data["4 · 放入表达矩阵<br/>和样本信息"]
        configure["修改参数单元格"]
        run["Run All"]
        results["5 · 检查表格、图片<br/>和 HTML 报告"]
        own_data --> configure --> run --> results
    end

    demo --> check
    check -->|"是 · 环境就绪"| own_data
    check -->|"否"| troubleshoot
    troubleshoot --> dependencies
    results -.->|"下一个项目"| own_data

    classDef setup fill:#eff6ff,stroke:#3b82f6,stroke-width:1.8px,color:#1e3a5f
    classDef gate fill:#fff7ed,stroke:#f97316,stroke-width:2.4px,color:#7c2d12
    classDef recovery fill:#fff1f2,stroke:#e11d48,stroke-width:1.8px,color:#881337
    classDef project fill:#ecfdf5,stroke:#10b981,stroke-width:1.8px,color:#14532d
    classDef result fill:#f0fdf4,stroke:#16a34a,stroke-width:2.4px,color:#14532d

    class install,dependencies,demo setup
    class check gate
    class troubleshoot recovery
    class own_data,configure,run project
    class results result
```

> 💡 第 1–3 步只需做**一次**（搭好环境），以后每次分析只需做第 4–5 步。

如果使用 Codex 或 Claude Code，也可以调用统一入口 skill（维护在中央集合
[`agent-ready-research-skills`](https://github.com/yelu61/agent-ready-research-skills)，
安装/链接后即可全局调用，本仓库不再内置）：

```text
Use $bulk-rnaseq-analysis to inspect my data and choose the correct workflow.
```

Skill 会先判断输入是本地/GEO 表达矩阵，还是 TCGA/TARGET/GTEx
肿瘤队列，再选择 `RNAseq-Templates` 或独立的 TCGA Toolkit。它不会把
TPM/VST 错当作 DESeq2 原始 counts，也不会把 VST/rlog 当作 TME 所需的
TPM。

真实项目中，让 Skill 根据样本信息与研究背景生成项目配置。General notebook
便于逐阶段检查，CLI 便于批量执行；两者都将正式运行保存在明确的
`analysis/runs/<run_id>/`。不要把输出写到 `notebooks/` 旁边。标准交付由
公共导出器生成模块式 `results/`，包含实体文件和来源清单，不需要访问
原始 run 才能查看。这次同一引擎的整合仅覆盖 General，其他五类专题
notebook 与 runner 还没有统一。
详见 [真实项目输出结构](references/PROJECT_OUTPUT_LAYOUT.md)。

---

## 你需要准备的

1. 一台电脑（Windows / macOS / Linux 都可以）
2. 已经安装好的 **R** 和 **RStudio**（见下方安装步骤）
3. 你的 RNA-seq count 表达矩阵文件（基因 × 样本）
4. 你的样本分组信息

---

## 第一步：安装 R 和 RStudio

### 1.1 安装 R

1. 打开浏览器，访问：https://cloud.r-project.org/
2. 点击与你电脑系统对应的链接：
   - Windows 用户：Download R for Windows → base → Download R-4.x.x for Windows
   - macOS 用户：Download R for macOS → 选择第一个 `.pkg` 文件下载安装
3. 下载后双击安装，全部点"继续"即可

### 1.2 安装 RStudio

1. 访问：https://posit.co/download/rstudio-desktop/
2. 点击 **Download RStudio Desktop**
3. 下载后双击安装

安装完成后，打开 RStudio，你应该看到一个有 4 个面板的窗口。

---

## 第二步：安装分析所需的所有 R 包

1. 下载或克隆本仓库到电脑本地
2. 在 RStudio 中把工作目录设为仓库文件夹（**Session → Set Working Directory → Choose Directory...**）
3. 在 RStudio 左下角找到 **Console** 面板（有一个 `>` 提示符）
4. 复制粘贴下面这行代码，按回车：

```r
source("install_dependencies.R")
```

如果使用的是 **Terminal/终端** 而非 R Console，则输入：

```bash
Rscript install_dependencies.R
```

这会开始下载安装所有需要的包，**第一次可能需要 10-30 分钟**，请耐心等待，不要关闭 RStudio。

---

## 第三步：运行演示（Demo）

仓库里已经准备好了可以一键跑通的演示数据。

1. 在 RStudio 右下角 **Files** 面板中，依次打开：
   ```
   examples → demo_RNAseq_General → RNAseq_General.ipynb
   ```
   或者：
   ```
   examples → demo_RNAseq_limma_voom → RNAseq_limma_voom_Template.ipynb
   examples → demo_RNAseq_WGCNA → RNAseq_WGCNA_Template.ipynb
   ```
2. 如果提示需要安装 Jupyter/IRkernel，按照提示安装即可
3. 打开后，点击菜单 **Cell → Run All**
4. 等待几分钟，左侧会生成输出文件夹。

演示跑通说明其覆盖的输入和方法可执行；真实项目所需的其他模块、网络
参考和科学设计仍需检查。

---

## 第四步：换成你自己的数据

### 4.1 准备输入文件

#### 文件 1：表达矩阵（必需）

格式示例（`counts.tsv`）：

| gene_name | gene_biotype | Sample_A | Sample_B | Sample_C | Sample_D |
|-----------|--------------|----------|----------|----------|----------|
| Gene1     | protein_coding | 100      | 120      | 80       | 200      |
| Gene2     | protein_coding | 50       | 45       | 60       | 55       |

要求：
- 必须是**原始 count 值**（整数，不能是 TPM/FPKM）
- 必须有一列基因名（如 `gene_name`）
- 如果有 `gene_biotype` 列，可以自动过滤蛋白编码基因
- 文件可以是 `.tsv`、`.csv` 或 `.xlsx`

#### 文件 2：样本分组信息（可选但推荐）

格式示例（`metadata.csv`）：

| sample    | condition |
|-----------|-----------|
| Sample_A  | Control   |
| Sample_B  | Control   |
| Sample_C  | Treatment |
| Sample_D  | Treatment |

### 4.2 准备项目配置和 notebook

1. 将 `templates/General/config.R` 复制到项目的 `workflows/bulk-rnaseq/config/config.R`，将 `notebooks/RNAseq_General.ipynb` 放到项目的 `workflows/bulk-rnaseq/notebooks/`；已有项目可保留自己的规范目录，并在首格设置对应路径。
2. 在 notebook 首个代码 cell 设置 `CONFIG_FILE`、`RUN_DIR`、`LIB_DIR`，分别指向项目配置、新的 `analysis/runs/<run_id>/` 和固定版本 backend 的 `RNAseq_lib/`。输入文件使用绝对路径。不复制共享 helper 或已运行演示的全部输出。
3. 原始表达矩阵与 metadata 保留在项目数据目录。General 不会仅因发现 `metadata.csv` 就自动读取分组；配置中的样本/分组向量必须按真实 metadata 填写并核对顺序。这个 notebook 可以完成正式分析，不需要另外再跑一次 CLI。

### 4.3 修改参数

1. 打开项目自己的 `config.R`
2. 根据输入表和 metadata 修改配置；以下示例展示主要字段：

```r
SPECIES       <- "mouse"                    # 改成 "mouse" 或 "human"
INPUT_FILE    <- "/path/to/project/data/counts.tsv"  # 改成输入文件绝对路径
INPUT_FORMAT  <- "tsv"                      # tsv / csv / excel
GENE_NAME_COL <- "gene_name"                # 你的基因名列名
BIOTYPE_COL   <- "gene_biotype"             # 如果没有这一列，改成 NULL

SAMPLE_NAMES <- c("Sample_A", "Sample_B", "Sample_C", "Sample_D")
COUNT_COLS   <- SAMPLE_NAMES
GROUPS       <- c("Control", "Control", "Treatment", "Treatment")
GROUP_LEVELS <- c("Control", "Treatment")

COMPARISONS <- list(
  c("Treatment_vs_Control", "Treatment", "Control")
)
```

同时检查批次/配对、`THRESHOLD_GRID`、`custom_gene_sets`、`KEY_GENES` 和模块
开关，替换模板里的示例生物学背景。没有需要分析的自定义集合时可以设置
`custom_gene_sets <- list()`、`KEY_GENES <- character(0)`。
参数含义见 [参数速查](references/PARAMETER_REFERENCE.md)。

### 4.4 运行分析

逐 cell 执行并查看输入、QC 和模型；确认配置与研究设计相符后继续剩余阶段，
也可执行 **Run All**。14 个阶段共用一份实现，状态写入 `workflow_status.csv`。
失败或意外缺失的必要步骤需解决；不能把报错当成“没有显著结果”。

---

## 第五步：查看结果

跑完后，在显式设置的 `RUN_DIR` 中查看：

```text
1-DEG/                          <- 差异表达表格
2-GSEA/                         <- 富集分析结果
3-Visualization/                <- PDF 图片
Analysis_summary.txt            <- 文字版分析摘要
sessionInfo.txt                 <- 运行环境记录
workflow_status.csv             <- 14 阶段的执行状态
workflow_state.rds              <- 已保存工作流状态（续算用）
```

### 重要输出文件

| 文件/文件夹 | 含义 |
|-------------|------|
| `1-DEG/DEG_threshold_summary.csv` | 每个比较上下调基因数量 |
| `1-DEG/all_genes/` | 所有基因的 DESeq2 完整结果 |
| `1-DEG/<threshold>/DEG_results_*.csv` | 对应阈值下真正筛选出的 DEG；零结果保留表头 |
| `3-Visualization/<threshold>/DEG/Volcano_*.pdf` | 各阈值的火山图 |
| `3-Visualization/<threshold>/DEG/Heatmap_topDEGs_*.pdf` | 各阈值与比较的差异基因热图，有适用基因时生成 |
| `3-Visualization/<threshold>/` | GO/KEGG ORA 常规图及对应 ORA/Overlap 子目录 |
| `3-Visualization/GSEA/` | 基于全基因排序、与 DEG 阈值无关的 GSEA 图 |
| `2-GSEA/ORA_job_status.csv` | 每个阈值、比较、数据库和方向的执行状态 |

`DEFAULT_THRESHOLD` 只决定优先展示；所有声明的 padj/pvalue 层都会生成
适用下游，pvalue 层仍按探索性结果解释。验收后通过公共工具导出：

```bash
Rscript /path/to/backend/tools/export_results.R \
  /path/to/project/analysis/runs/primary /path/to/project/results
```

`results/README.html` 可以直接打开，整个目录可以复制给合作者。结果按
QC、DEG、ORA、GSEA、自定义基因等模块组织，`MANIFEST.tsv` 保存来源与校验和。
目标目录须不存在、为空或仅有普通 `README.md`（原样保留）。已完成交付不覆盖。
后续换阈值或基因集使用 [派生工作流](references/GENERAL_WORKFLOW.md#reuse-saved-results-through-a-derivative)，
不需要重新编写标准补图脚本或无故重拟合模型。

---

## 常见问题

### Q1: 运行中报错"找不到文件"

检查 `INPUT_FILE` 的路径是否正确。推荐填写实际文件的绝对路径：

```r
INPUT_FILE <- "/path/to/project/data/your_file.tsv"
```

如果使用相对路径，它相对于 `RUN_DIR`，不是相对于 `config.R` 或 notebook。

### Q2: 我不知道分组怎么写

假设你有 3 个对照和 3 个处理：

```r
SAMPLE_NAMES <- c("Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3")
GROUPS       <- c("Control", "Control", "Control", "Treatment", "Treatment", "Treatment")
GROUP_LEVELS <- c("Control", "Treatment")
```

`SAMPLE_NAMES` 必须与表达矩阵里的列名完全一致。

### Q3: 我只有一个比较，不需要 compareCluster

把下面这行改成 `FALSE`：

```r
RUN_COMPARECLUSTER <- FALSE
```

### Q4: 安装依赖时某个包失败

在 RStudio Console 中单独运行：

```r
install.packages("包名")
```

如果提示 Bioconductor 包失败：

```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("包名")
```

---

## 验证安装

安装完成后，建议运行仓库自带的 smoke test 确认环境和核心流程正常：

```r
Rscript examples/run_demo_smoke_test.R
```

如果显示 `Smoke test PASSED`，说明该演示覆盖的核心路径通过；未启用的
可选分析、在线参考及真实项目设计仍需单独检查。

> General 中零 DEG、零富集条目、不可适用与失败有不同状态。没有适用数据
> 时不强制生成误导性的图；空表和状态说明仍应保留。网络调用失败需要修复，
> 或在分析计划允许时明确关闭对应模块，不把失败登记成空结果。

---

## 下一步

跑通通用流程后，根据你的分析目的选择专题模板。更详细的对比和决策流程请参考 [references/TEMPLATE_SELECTION.md](references/TEMPLATE_SELECTION.md)。

| 分析目的 | 使用模板 |
|----------|----------|
| 两组/多组差异表达 | `RNAseq_General.ipynb` |
| 时间序列/药物处理梯度 | `RNAseq_TimeCourse_Template.ipynb` |
| 肿瘤微环境免疫细胞浸润 | `RNAseq_TME_Deconvolution_Template.ipynb` |
| 共表达网络/WGCNA | `RNAseq_WGCNA_Template.ipynb` |
| TCGA/GEO 公共数据挖掘 | `RNAseq_TCGA_GEO_Template.ipynb` |
| limma-voom 替代 DESeq2 | `RNAseq_limma_voom_Template.ipynb` |

---

## 更多故障排查

更完整的故障排查请查看 [references/TROUBLESHOOTING.md](references/TROUBLESHOOTING.md)。

---

## 需要帮助？

如果按本指南操作仍然无法运行，请准备以下信息寻求帮助：

1. 你操作到哪一步出错
2. 完整的错误提示（红色文字）
3. 你的参数配置截图或复制文本
4. `sessionInfo.txt` 文件内容
