# General 模板 — notebook 与 CLI 共用分析工作流

`notebooks/RNAseq_General.ipynb` 是主要交互入口，可以逐 cell 配置、执行、查看
中间对象和图；`run_analysis.R` 用于批量或无人值守运行。两者调用
`RNAseq_lib/general_workflow.R` 与本目录 `pipeline.R` 中同一套 14 阶段实现。
正式分析的判断依据是执行记录、产物验收和科学审阅，不要求把 notebook
转换成项目脚本。完整接口和交付约定见 [General workflow contract](../../references/GENERAL_WORKFLOW.md)。

## 用法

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

`config.R` 的 `RUN_ROLE`、`PARENT_RUN_ID`、`RUN_CHANGE_NOTE` 和
`RUN_RETENTION` 记录 candidate/canonical/sensitivity 等生命周期信息。完成
多个 run 后执行 `Rscript /path/to/backend/tools/build_run_registry.R /path/to/project/analysis/runs`，
生成 `RUN_REGISTRY.csv`。新版 `run_inputs.csv` 校验已声明的主/辅助/参考文件，
`run_runtime.csv` 记录 R/包版本。只有完整 schema-v2 签名才参与候选重复分组；
General 的在线 KEGG 参考未留存，因此不满足完整条件。`duplicate_of` 不能
作为自动清理依据；详见 [冻结审计](../../references/FREEZE_AUDIT.md)。

## 可选分析开关(config.R)

| 开关 | 作用 | 依赖 |
|---|---|---|
| `RUN_ORA` / `RUN_GSEA` / `RUN_GSVA` | 分别控制 ORA、全排序 GSEA、自定义基因集评分 | 对应富集/评分依赖及参考 |
| `RUN_KEGG` | 显式启停 KEGG ORA/GSEA | 在线服务或配置的冻结参考 |
| `RUN_TF_ANALYSIS` | DoRothEA/VIPER 转录因子活性 | dorothea, viper, limma；前两者需额外安装，默认安装脚本未包含 |
| `RUN_TME` | 肿瘤微环境去卷积（ESTIMATE / IOBR / ssGSEA)，输出到 `4-TME/` | 按子开关需要 IOBR、estimate、GSVA；小鼠默认使用本地 babelgene |
| `RUN_COMPARECLUSTER` | 每个阈值执行适用的 compareCluster 富集比较 | 至少两个适用基因集合 |
| `EXPORT_EXCEL` | 导出多阈值 DEG 到 `1-DEG/DEG_results.xlsx` | openxlsx |
| `GENERATE_HTML_REPORT` | 渲染统一 HTML 报告 | quarto CLI 或 rmarkdown |

`THRESHOLD_GRID` 的每一行都会驱动 DEG 表、火山图、topDEG 热图、ORA
all/up/down、常规富集图、主题图、已启用的 compareCluster 和适用的交集图。
`DEFAULT_THRESHOLD` 决定优先展示，不限制执行范围。`p_column = "pvalue"`
层保持探索性解释，但同样完整执行。没有 DEG/富集条目时保留空表和状态；
接口调用失败单独记录为失败。QC、模型、全基因统计与全排序 GSEA 不按
筛选阈值重复执行。

**TME 特别注意**：去卷积用 TPM，不能从 VST 还原。`RUN_TME=TRUE` 会重新读取全量原输入，保留最终纳入的样本，先用全部特征及匹配长度计算 TPM，再做 symbol/同源映射；DEG 和 biotype 过滤不再改变 TPM 分母。`TME_GENE_ID_COLUMN` 可指定唯一稳定 ID，默认优先 `gene_id/Geneid`，否则用 `GENE_NAME_COL`：
- 有长度列 → 设 `TME_GENE_LENGTH_COLUMN <- "gene_length"`;
- 优先使用与计数注释一致的外显子/feature 长度（如 featureCounts `Length`），不能把包含内含子的整个基因跨度直接当作同等长度。
- 起止坐标仅在其定义符合计数量化单位时作为备用；需记录长度来源。
- General 与专题 TME 现在共享映射流程：优先原表 symbol 注释，必要时做本物种 Ensembl→symbol；小鼠默认用本地 babelgene 转人源直系同源。IOBR 仍须验证方法参考缓存。
- 显式设置 `TME_ORTHOLOG_CACHE` 可继续使用旧 biomaRt/缓存路径；缺失映射可能联网，失败时缓存降级会警告。固定此选择及缓存版本，避免两次分析使用不同映射来源。
- General runner 默认 IOBR 方法为 `estimate/cibersort/epic/mcpcounter`；`xcell` 需要在线 biomaRt，只有在网络和参考库已验证时才显式加入。
- 子开关 `RUN_TME_ESTIMATE` / `RUN_TME_IOBR` / `RUN_TME_SSGSEA` 可分别控制三个方法。
- 导出的 `TME_gene_mapping.csv`、`TME_input_coverage.csv` 与 `ssGSEA_signature_coverage.csv` 记录转换来源和覆盖度。当前 ssGSEA 使用 `ssgseaParam()`；旧 v0.11.0 的同名结果实际为 GSVA，需新建 run 重算。General 不含本地 native CIBERSORT，需要人/鼠本地参考分支时使用专题 TME。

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

`workflow_status.csv` 记录全部阶段，ORA 另有 `ORA_job_status.csv`。失败、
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
