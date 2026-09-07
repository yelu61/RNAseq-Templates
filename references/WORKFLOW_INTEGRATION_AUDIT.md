# RNAseq 工作流、技能协作与交付审计

日期：2026-09-07。RNAseq-Templates 检查版本：`30a1f7ebd9f329c755acf8994e1e78bc44fa0626`。

> 后续状态：用户已授权并完成本轮 General 与两个 skill 的修改及本地验收。
> 参见[当前工作流契约](GENERAL_WORKFLOW.md)和[执行证据](validation/2026-09-07-workflow/README.md)。
> 下文保留修改前的审计事实及当时行号，不作为当前代码行为说明；ZJF 原项目和副本未迁移。

本次检查回答真实使用中需要调整什么；不是已经完成的修复记录。检查对象为本仓库、
本机安装的 `bulk-rnaseq-analysis` / `manage-research-project`，以及用户指定的
`202608ZJF` 与 `202608ZJF_副本`。未修改分析代码、skill、研究项目、数据或既有输出；
只新增本说明。上游 FASTQ 处理由用户的 Upstream-Pipelines 负责，不属于此次扩展范围。

## 判断

当前较成熟的是共享分析函数及部分工程防护。交互入口一致性、多阈值完整性、变更后的
局部执行、结果交付和两项 skill 的协作尚未形成一致、可验收的使用流程。
此前“稳定维护基线”的结论只适用于其已验收范围，不代表这些真实项目体验已经完成。

用户偏好明确：notebook 应当能够清楚地完成正式分析；声明的多个阈值应完整驱动其
相关下游；结果应按分析模块组织、便于独立分享。后续实现应以这些要求为验收条件。

## 1. 执行入口：共享 helper 没有阻止上层流程分叉

| 入口 | 当前用途 | 核实的问题 |
|---|---|---|
| General CLI | 顺序执行主流程，支持可选 TME、缓存、运行清单 | 1,024 行顺序脚本；缺少统一的分步调用与补全派生结果入口 |
| RNAseq_General | 可逐 cell 执行完整常规分析 | 与 CLI 的可选模块、运行记录、缓存和部分配对检验不同 |
| RNAseq_General_RunReview | 读取完成的 run，查看部分表、补选定基因图或 GSVA | 不覆盖完整分析或全部阈值；另有统计参数默认值 |
| visualize_results.R | 关键基因、选定 GSEA 曲线、ORA 主题重绘 | 自有配置并切换到脚本目录，使用说明要求复制并改脚本 |

RunReview 于 2026-08-22 的 `20e4eb8` 提交加入，属于后加的运行治理方案；
不是原 General notebook 自动分离出来的完整审阅层。

需要优先修复的统计漂移：

- CLI 已向 GSVA 比较传入 `pair_id`，向有关图传入 `pair_col`
  （`templates/General/run_analysis.R:598,622,667`）。
- 完整 notebook 的 GSVA 比较、单基因图没有相应传递
  （`notebooks/RNAseq_General.ipynb:1406,1550`，代码 cell 47、51）。
- RunReview 的选定基因和可选 GSVA 固定使用 `t.test/BH`，默认全部组两两比较，
  未继承源 run 的配对和比较配置（`notebooks/RNAseq_General_RunReview.R:119,157`）。
- 重绘脚本也固定 `t.test/BH` 且未传配对
  （`templates/General/visualize_results.R:106`）。

这意味着换入口或重绘可能改变图内统计，不能仅将其解释为文件名或界面差异。
当前 notebook 相关测试主要检查代码字符串和禁止调用，不是同输入、同配置的执行结果对照。

调整：先修一致性，再把 General 的现有阶段提取为共用函数。notebook 分 cell 调用并
显示结果，CLI 顺序调用同样阶段；保持一份统计配置。notebook 可以成为正式入口，
前提是清洁内核顺序执行、输入和配置可追溯、输出验收与 CLI 相同。不要仅把 notebook
变成一格启动 CLI 的外壳。RunReview 降为可选便捷工具，不再默认每项目创建第二本。

## 2. 多阈值：已支持混合 p 列，但覆盖不完整

`THRESHOLD_GRID$p_column` 已支持 `padj` 和 `pvalue` 混合，不需再建第二套分析。

| 产物/步骤 | 当前执行范围 | 目标 |
|---|---|---|
| DEG 标记表、Excel、数量汇总 | 全阈值 | 明确全基因表与筛选 DEG 表的区别 |
| GO/KEGG ORA all/up/down 及常规富集图 | 全阈值 | 保持覆盖，补全状态和空结果契约 |
| 火山图、topDEG 热图 | 默认阈值 | 全阈值 |
| ORA theme、compareCluster | 默认阈值 | 全阈值；条件不适用时明确记录 |
| DEG overlap/UpSet/Jaccard/common genes | 默认阈值 | 全阈值 |
| 报告详细浏览和导出 | 主要呈现默认阈值 | 所有声明阈值均可完整访问 |

位置：`RNAseq_lib/enrichment_utils.R:223` 的 ORA 循环，以及
`templates/General/run_analysis.R:321,343,471,526,684` 的默认阈值分支。

另一个易误读的契约：`mark_deg_by_threshold()` 保留全基因并添加 significance；
`write_deg_threshold_outputs()` 直接导出这张表（`RNAseq_lib/deg_utils.R:128,217`）。
目录和文件名容易让人以为文件只含 DEG。ZJF 后来在项目内另加过滤补丁。
应稳定区分 `all_genes` 与每阈值真正命中的 DEG 表，明确是否保留分类全表，
并测试空 DEG 的 CSV/Excel 行为；不要让项目自行猜测和修补语义。

自动展开原则：凡输入依赖 DEG 集合的步骤，按已声明阈值展开。QC、VST、模型拟合、
完整基因统计、全排序 GSEA、固定集合 GSVA、固定关键基因图与 TME 不因 DEG 筛选阈值
增加而重复计算。改变这些步骤自身的输入或参数，才重算相应阶段。

`DEFAULT_THRESHOLD` 只控制优先阅读与主叙述，不控制其他阈值是否计算。
nominal-P 层保持探索性标签，同时完整交付；证据等级与产物完整性是两个维度。

## 3. 完成、无发现、不适用和失败必须分开

GO/KEGG ORA wrapper 会把部分调用错误转换为 `NULL`，映射基因不足也返回 `NULL`
（`RNAseq_lib/enrichment_utils.R:27–63`）。汇总主要记录 term 数，缺少状态原因；
因此错误、未执行与正常零发现可能都表现为 0、没有图或表。

调整为每个比较 × 阈值 × 数据库 × 方向记录完成状态，至少区分：

- 完成且有结果；
- 完成但无可报告结果；
- 不适用，包括输入集合为空或不足；
- 用户配置关闭；
- 失败，附原因和受影响产物。

验收基于配置推导出的预期任务集合，而非仅检查若干文件或进程退出码。
无法绘制有意义图的空结果应有状态说明，不需要制造空白图。

## 4. ZJF 实例：临时适配已形成另一套主流程

截至检查时：

- `analysis/scripts/` 有 15 个脚本，`analysis/config/` 有 4 份配置。
- `02_run_main.R` 开头转交 `run_main_impl.R` 后退出；后方仍保留不可达的历史实现。
  `03`、`04`、`05` 入口采用同样方式。历史实现应由版本历史保存，当前执行文件应单义。
- `run_main_impl.R:42–44` 实际调用项目 `core_analysis.R`，没有调用中央 General runner。
  `core_analysis.R` 自行建立矩阵、过滤、拟合 DESeq2、导出和执行 GSVA；仅复用部分 helper。
- 项目 `formal_postprocess.R` 又用 510 行完成离线富集、统计修订和正式图。
- 当前主 run `20260905_main_06` 有 95 个文件，正式图登记 F01–F09；敏感性 run 增加 F10。
  results 的 34 个图文件对应这 10 个逻辑图的多种格式，不等于完整常规图集。
- `_qa_archive/` 内保留 main_02–05 和 sensitivity_02–05。迁移记录包括图/方法 QA、
  DEG tier 表含全基因，以及空 tier Excel 失败等原因。

项目定制的新增数值对比、留一法与背景解释可以合理保留；常规离线参考、配置传递、
阈值图、标准重绘、打包和登记应由共享实现承担。单纯“限制脚本数量”不会消除接口缺口。

建议优先给已有公共实现补齐有限接口：冻结参考输入、自定义 GSEA 集合、统一样式配置、
保存模型/表的下游调用、结果导出。无需为单个项目引入通用插件框架或无限扩展点。

## 5. 交付目录：采用用户的模块导航，同时核对内容版本

原项目 results 有 100 个非隐藏文件，按科学问题组织；副本有 716 个非隐藏文件：
571 PDF、143 CSV、1 XLSX、1 RDS，按 QC/DEG/ORA/GSEA/custom genes 组织。
两者并非仅把相同文件换了目录，交付范围和计算来源也不同。

SHA-256 比对副本与原项目现存 native runs：

- 558 个副本文件能找到完全相同字节；
- 544 个与已标记 superseded 的 `20260904_main_01` 相同；
- 16 个与当前主 run `20260905_main_06` 相同；
- 上述 run 匹配可能重叠；158 个文件未在现存 runs 找到字节匹配。

字节相同不能独立证明复制来源或统计正确性；未匹配也不等于错误，PDF 重新渲染就可能
改变字节。因此副本适合作为布局和覆盖要求参考，不能直接作为全部当前结果的真值。
后续应按该布局从核准来源重建，显式处理历史或未定位项。

本次未发现 results 内符号链接，也未在现有 MD/HTML 中检出指向外部的本地浏览链接。
当前困难主要是覆盖范围、导航结构和版本来源；不能把它笼统归因为软链接。

建议常规 RNA-seq 交付结构：

```text
results/
  README.html
  MANIFEST.tsv
  00_report/
  01_qc/             tables/ figures/
  02_degs/           tables/ figures/
  03_ORA/            tables/ figures/
  04_GSEA/           tables/ figures/
  05_custom_genes/   tables/ figures/
  06_sensitivity/    tables/ figures/  # 实际需要时
```

DEG/ORA 的 tables 与 figures 内采用相同阈值名，再用比较名定位文件；GSEA/GSVA
不复制到每个 DEG 阈值下。科学问题作为报告目录、索引或清单字段保留，不强迫成为
唯一的文件目录结构。缓存 RDS 归运行包，避免把它混放为 ORA 交付表。

完整标准结果作为可分享包；精选主图由报告索引引用。结果包是有来源清单的实体副本，
允许必要的受管理复制。浏览所需图、表、报告资源必须在包内；源 run 路径仅作为
追溯信息，不成为收件人的访问依赖。导出应由公共工具按产物清单生成，不由每项目
新增 glob/copy 脚本决定是否漏掉内容。

新布局可让 run 内用于交付的模块树与 results 保持一致，模型、日志、配置和缓存另存。
旧版 native 目录用一个公共映射适配；不要直接移动或覆盖旧 run。

## 6. 两项 skill 的职责与契约问题

### bulk-rnaseq-analysis

1. `references/output-contract.md:63–76` 把 notebook 输出定义为不可交付，
   要求转正式时再跑 CLI。应改为按用户偏好选等价入口，执行与验证决定是否正式。
2. 将“声明多个阈值”解释为完整的相关下游任务集合，不能默认只补一张 DEG 表。
3. 标准流程复用后端；发现共享缺口时将缺口明确登记，防止不断在项目中复制核心逻辑。
4. 增加变更影响规则：数据/样本/设计改变需新核心拟合；仅 DEG cutoff 改变复用全表
   并重做阈值派生；基因集改变重做其评分/富集；颜色/标签/报告只重绘或重渲染。
   影响模型的 alpha/独立过滤等参数不能错误视为纯显示阈值。
5. 从配置生成预期产物并验收，产出领域结果解释；不能把 capability preflight 的
   ready 当作已完成分析的科学签署。

### manage-research-project

1. `references/layout-contract.md:47–50` 强制成熟 notebook 转脚本再跑，超出通用
   项目管理应决定的范围。应移除界面限制，保留可追溯和验收要求。
2. `references/layout-contract.md:54–64` 强制 results 按 question_id 组织。
   应允许用户认可的领域模块导航；只管理结果根目录职责、来源、当前版本与归档。
3. 目录规范应只有一个来源。两 skill v2 要求 workflows，而本仓库
   `PROJECT_OUTPUT_LAYOUT.md:14–25` 与 `BEST_PRACTICES.md:76–88` 仍展示旧结构。
   后端说明应布局中立，legacy 示例明确标注；已有项目不因此自动迁移。
4. 通用登记应读取 backend 原生 manifest，避免项目再手写一套 run/artifact/hash 逻辑。
   后端 RUN_REGISTRY.csv 与项目 RUNS.tsv 的 schema 不同，目前未见共享导入桥接工具。
5. bulk 的静态 capability verdict 与 manager 的、绑定实际运行证据的 readiness
   schema 不同。前者不是后者的替代品；应明确预检、执行验收、解释审阅的不同产物，
   自动转换共同来源字段，只登记实际完成的评估。
6. 修正通用 audit 的字段猜测。`scripts/audit_project.py:451–488` 把所有列名
   含 path 的内容当作文件路径；ZJF 的 path_or_value 同时存 commit，导致 5 条假警告。
   使用显式 schema/类型适配，不通过改写已完成 run 来消除审计噪声。
7. 常规状态更新应按触发条件由既有清单生成，避免反复增加解释同一事实的文档、门禁
   与审批。保存科学限制和来源，不把结构完整性夸大为科学有效性。

### 责任分配

| 责任 | 所有者 |
|---|---|
| 分析函数、步骤一致性、阈值展开、原生产物状态、重绘/导出 | RNAseq-Templates |
| 研究设计、输入与尺度、项目配置、入口选择、领域验收和解释 | bulk-rnaseq-analysis |
| 项目根层、源数据保护、通用登记、当前结果索引、归档 | manage-research-project |
| 科研特有的新对比/方法、背景解释 | 研究项目，调用公共实现并明确来源 |

## 7. Run 与版本管理应减少重复计算，保持当前入口稳定

保留已完成计算不可覆盖的原则；不要把每次画图和修正文案都当作新完整分析。
一个核心计算可以有多次派生执行，记录父计算和受影响阶段。失败尝试记在工作区或
尝试日志中，验收后再发布稳定结果包。正式变更有版本来源，但用户无需从 run 后缀
猜测当前版本。一个清单给出当前主分析、敏感性与交付包即可，不再增加平行注册表。

旧 runs 仅在核对来源依赖并获得整理授权后归档/裁剪。不能按 v 后缀或相似大小删除。
本次未执行迁移、裁剪或任何重算。

## 8. 建议实施顺序与可观察验收

具体工作包、三个组件的文件修改范围、依赖顺序和验收场景现统一维护在
[ROADMAP 的工作流整合记录](../ROADMAP.md#workflow-integration--2026-09-07)。
审计时该计划尚未实施；本节保留当时得出的优先级依据，实施状态见文首后续记录。

| 顺序 | 调整 | 验收 |
|---|---|---|
| P0 | 修配对/比较参数漂移；明确 DEG 筛选表；全阈值下游与空/错状态 | 同数据同配置各入口统计一致；混合 padj/pvalue 的预期任务无静默漏项 |
| P1 | 共用 General 阶段、正式 notebook 入口、现有重绘参数接口 | notebook 可逐步观察；CLI 与其调用同实现；改显示参数不再拟合模型 |
| P1 | 公共模块式结果导出、同名阈值树、自包含包 | results 独立复制后可浏览；所有声明产物或状态均在包内，来源清单可核对 |
| P1 | 同步两 skill 的入口/布局/交付契约与必要登记适配 | 全新常规项目不再临时编写 runner、阈值补图、复制打包和登记脚本 |
| P2 | 分阶段变更记录与当前结果索引；ZJF 受控迁移 | 原 run 不变；从核准来源生成用户认可布局，历史/未定位内容有明确处置 |

配对参数和静默遗漏可先按维护缺陷修复。新的共用阶段接口和交付布局应在明确的新开发
版本中实现，避免让冻结维护版本承担未说明的行为变化。无需扩展新的分析方法来解决
此次协调问题。

必须补的行为测试：

1. 小型非配对与配对数据，同配置 notebook/CLI 的数值结果和预期产物一致。
2. 两比较、padj 与 pvalue 两层，所有 DEG 依赖模块有产物或有原因的状态；
   主模型、GSEA、GSVA 不因增加阈值重复执行。
3. ORA 零 DEG、无富集和调用失败三种情况可机器区分。
4. 改 cutoff、KEY_GENES、颜色分别触发正确阶段，不改历史拟合与结果。
5. 空 DEG、长路径/空格、重启 R 内核、移动分享目录均有对应验证。
6. 交付完整性不以“文件越多越好”衡量，而以声明的模块、比较、阈值与输出类型的
   覆盖率衡量；精选报告和完整结果包同时可用。

## 本次实际执行的检查

- 读取代码、配置、两 skill 及相关契约；git history 核实 RunReview 来源。
- 读取 ZJF 状态、决策、实际 launcher/实现、运行和交付清单，检查副本模块树。
- SHA-256 比对副本 716 个非隐藏文件与原项目现存 native runs。
- 检查两个 results 的符号链接和 MD/HTML 本地浏览引用。
- 执行 `manage-research-project/scripts/audit_project.py`：0 error，5 warning；
  source integrity PASS，scientific_readiness 为 not_assessed。5 条 warning 均为
  commit 被误当文件路径，与项目记录相符。结构通过未覆盖上文体验与功能缺口。
- 本轮未运行 RNA-seq 分析、跨入口执行对照或完整测试；上文行为验收是后续要求。

相关仓库文档：[现行入口说明](../templates/General/README.md)、
[现行输出契约](PROJECT_OUTPUT_LAYOUT.md)、[生命周期](../BEST_PRACTICES.md)、
[此前冻结验收](FREEZE_AUDIT.md)。它们的冲突部分尚未在本轮改写。
