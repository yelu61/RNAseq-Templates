**RNAseq-Templates 科学性、准确性、先进性与全面性审计 · 2026-09-17**

> 此文件保留修复前的审计基线与反例。后续实施状态、回归和科学基准结果见
> [科学修复验收](SCIENTIFIC_REPAIR_2026-09-17.md)，不要把下文当作修复后的当前状态。

审计基线：`b28bc394e1c1ea30b8b984046826c0c5b3cada2e`。本轮直接审查源码、配置、测试、报告模板和方法原文，没有读取或调用任何 SKILL.md。保留已有 `skills/README.md` 路径改动；本轮仅新增审计材料，没有修改分析代码、两个 skill 或真实项目结果。

**核心判断**

本项目已经形成有价值的常规 bulk RNA-seq 下游分析框架，General 主线有相对扎实的统计基础和执行一致性。但目前不能评价为“只有文件结构问题，lib 的标准分析数值一定可靠”。本轮复现了会改变差异方向、富集显著性、配对模型、TPM、共同基因集合及报告结果归属的问题，并确认内置免疫签名与引用的原始参考不符；专题模块的成熟度明显不齐。

更准确的定位是：**常规分析可用、需要明确适用条件和项目复核的模板；尚不是所有已列模块均完成科学验收的分析平台。** 这些发现既不能证明所有历史结果有错，也不能用既往测试通过来排除受影响路径。

**特别需要优先处理的是默认 TME ssGSEA 参考。** 代码称其来自 Charoentong 2017 的 28 组签名；实际取得出版商原始 Table S6 后，28 组中没有一组与内置列表完全一致，原表 782 个独立基因，内置只有 193 个独立基因且另有多处增换。算法调用确实是 ssGSEA，并不等于参考正确。见 F19、专项 T8 及[逐组差异表](validation/2026-09-17-scientific-audit/topics/signature_original_vs_template.csv)。

| 评价维度 | 当前判断 | 依据与限制 |
|---|---|---|
| 科学性 | 主流方法选择合理，研究设计与结论边界传递不完整 | counts→DESeq2/voom、GSEA 全排名、GSVA 配对检验等有依据；复杂协变量、交互对比、纵向问题和患者单位尚不能统一表达 |
| 准确性 | 常规 General 正向核验通过，存在明确的条件性错误 | 本轮 1283 项已有断言通过，但新增反例发现上述数值/归属错误；不能把整个 lib 视作已全面正确 |
| 先进性 | 成熟方法整合较好，工程能力强于复杂统计能力 | shared notebook/CLI、多阈值、衍生复用、离线参考、输出追踪有价值；缺少充分的设计适配、参考校准、稳定性和独立验证 |
| 全面性 | 常规矩阵下游覆盖较广，专题深度不足 | 覆盖 QC、DEG、ORA/GSEA/GSVA、TME、WGCNA、时间序列及公共队列；各模块并非同等完成，GEO、生存及复杂纵向尤其需要收窄声明 |

不采用缺乏标尺的百分制分数。这里的“全面”按用户明确的**表达矩阵之后**评估；FASTQ 质控、比对、定量由 Upstream-Pipelines 负责，不计为本项目缺项。上游计数尺度、特征定义、参考注释和有效长度仍必须传递给下游。

**本轮实际验证了什么**

| 检查 | 观察结果 | 能证明的范围 |
|---|---|---|
| 当前 `Rscript tests/testthat.R` | 1283 PASS、0 FAIL、0 SKIP、3 WARN；52.6 秒 | 已有测试案例通过；3 条警告来自 UpSetR 调用弃用 ggplot2 接口 |
| `Rscript tests/validate_notebooks.R` | 10 notebooks、20 个 R library 文件通过 | notebook/脚本结构与语法检查；不是 10 个 notebook 全部运行 |
| General CLI 与全新 IRkernel notebook | 1500 genes、6 samples、3 对样本、2 个相反比较、3 个阈值层；15 个代码单元、0 error、30 个 PNG 输出 | 模型结果、VST、ORA、GSEA、配对 GSVA 数值一致；36 个 ORA 任务状态符合预期 |
| 衍生与交付集成 | 零结果衍生复用 model/GSEA，父结果字节不变；导出搬移后链接与校验和通过 | 当前离线合成案例下的复用和交付正确性 |
| 独立 ORA 概率复算 | `phyper` 与实际 ORA 的 P 均为 `6.769382e-07`，差为 0 | 指定背景与冻结参考下的超几何实现正确 |
| 原始免疫参考逐项比对 | 出版商 Table S6 对照静态 `immune_gene_sets`，28 组均不完全相同 | 源码声称的参考与实际参考不同；未把它等同于在任意数据集上量化出的评分误差 |
| GSEA 独立检查 | 200 个基因即使均非 DEG 仍进入排名；4/5 集合满足实际 overlap；BH 最大差 `2.71e-20` | 排名、集合大小、NES 正负方向和 BH 家族在此案例正确 |
| 新增反例 | 见下方及三个专项报告 | 定位当前缺陷；不会混入已有测试 PASS 数量 |
| 图件实际检查 | 渲染查看合成 General 火山图和 TME P 值标注图 | 核验选定图的方向/阈值及标注，不代表所有产出均经视觉审阅 |

完整记录在 [审计证据目录](validation/2026-09-17-scientific-audit/README.md)。首次 notebook 测试受到沙箱本机回环端口限制；获准运行本地内核后，使用全新临时目录重试并通过，没有安装依赖。3 条测试警告与集成日志中的图形警告均保留。

本轮**未**重新跑六个完整 demo、下载 GDC/GEO 全队列、运行完整可选 TF/IOBR 网络路径、恢复第二套独立环境或重算任何真实项目。旧的六 demo 验收记录仍是其原日期的证据。本轮 General 集成关闭了 TF、TME 和 HTML 渲染；报告源选择问题通过直接执行当前报告函数复现，未将其描述成新跑了完整 HTML。

**需要先修复的当前缺陷**

P1 表示会影响主要科学数值、设计或结果归属，启用受影响路径前应优先修复；P2 表示有特定触发条件的配置、汇总、来源或执行契约问题。优先级不表示每次运行必然触发。

| ID | 优先级、位置 | 触发与本轮证据 | 影响与最小整改 |
|---|---|---|---|
| F19 | P1 · `RNAseq_lib/tme_utils.R:3–35,202` | 内置默认列表声称来自 Charoentong 2017。原始 S6 为 782 条/782 独立 gene，内置为 331 条/193 独立 gene；28 组精确一致为 0。Activated CD8 两边都含 26 基因但仅 10 个相同；Macrophage 原 33/内置 15，仅按原始 symbol 比对交集为 0 | 不是所引方法的原始参考，分数和细胞型解释缺少相同的验证依据。默认加载带来源/哈希的原表；若保留自定义 marker panel，应改名、说明改编并单独验证；重算受影响 ssGSEA，勿泛化到全部 DEG |
| F01 | P1 · `templates/Limma_Voom/run_analysis.R:126–127` | 带正确样本名的 GROUPS 顺序与矩阵不同，校验通过却按位置建模。实际 counts→TMM→voom 路径的 LFC 从 `+2.818415` 变成 `−2.818415`，padj 仍为 `6.625055e−56` | 方向及下游上下调解释错误。以矩阵列名对齐 GROUPS/BATCH_VECTOR；测试 runner 而不只测试孤立对齐函数 |
| F02 | P1 · `templates/Limma_Voom/run_analysis.R:179` | 模型使用过滤后的 dge，ORA universe 却来自过滤前 countData。示例由 1000 行过滤至 100 行，同一 20 基因列表中 4 个落在大小为 10 的通路；背景不同使 P 从 `0.1095719` 变成 `2.273023e−05` | 未被检验的基因参与背景，可能夸大或改变富集。背景须匹配当前比较的可选基因范围并保存名单；数值例要求额外背景基因有相应注释 |
| F03 | P1 · `RNAseq_lib/data_utils.R:570–578`；General/TME 默认配置 | 未指定长度列时，用 `gene_end−gene_start+1`；显式长度列拼错也退回此分支。两个外显子长度相等、基因跨度不同的基因，等 counts 的 TPM 比例由 `1:1` 变成 `100:1` | 外显子计数搭配基因组跨度会算错 TPM，影响依赖它的 TME；不影响不使用该 TPM 的主 DESeq2 counts 模型。要求匹配计数定义的长度，指定列缺失时报错 |
| F04 | P1 · `RNAseq_lib/timecourse_utils.R:239–253`；TimeCourse runner | 指定 `SUBJECT_COL=patient_id` 但仅存在 `patient` 时，实际完成的 DESeq2 design 为 `~time`；正确列时为 `~patient+time` | 显式请求的重复测量设计被静默去掉。缺少请求变量必须停止；保存最终公式、样本及实验单位 |
| F05 | P1 · `RNAseq_lib/tcga_utils.R:108–128` | DEAD/death=100/followup=200 得到事件时间 200；Unknown 被变成删失；DEAD 缺死亡日期时仍可把随访当事件时间；同一患者多个样本均保留 | 端点或独立单位可错误。严格区分事件/删失/未知；处理冲突；按患者预设主样本规则。已经在外部完成这些清洗的输入不一定受影响 |
| F06 | P1 · `RNAseq_lib/tme_utils.R:590–599,810–847` | `stat_compare_means(comparisons=...)` 不采用传入的 BH 参数。三组例实际图标 `0.0072`，BH 应为 `0.0215` | 调用接口暗示已校正但图上是原始 P。先生成唯一统计表，明确 celltype×comparison 的检验家族，再供全部图复用；本反例验证图层，非去卷积真值 |
| F07 | P1 · `RNAseq_lib/pathway_utils.R:174–183` | `pair_id` 与 `exact_permutation=TRUE` 同时开启。6 对样本被枚举为 924 种独立组排列，P=`0.8722944`；正确对内交换 64 种，P=`0.03125` | 稳健性列检验了错误的交换假设。做对内交换，或拒绝此未支持组合。**默认 General 没有开启这个 exact 参数**，其配对 t 检验本轮通过 |
| F08 | P1 · `reports/analysis_report.qmd:168`，对应 Rmd | 查询 `A_vs_C` 时，通配正则也读取 `B_A_vs_C`；当前完整 `ora_top_terms()` 实际将后者条目列在前者结果中 | HTML 的生物学结果归属错，原始 ORA CSV 本身不变。采用精确文件名/manifest lookup，并保留 source comparison |
| F09 | P2 · `RNAseq_lib/deg_utils.R:382–384`；`General/pipeline.R:526–535` | 三比较集合 `{G1},{G1},{}`，真实 overlap stage 写出包含 G1 的 common_genes.csv，状态 completed | 丢弃空集合使“共同基因”变成非空子集交集。保留全部命名空集；显示层省略不能改变统计交集；各阈值/方向均可能触发 |
| F10 | P2 · `limma_voom_utils.R:145–153`；`timecourse_utils.R:288–305` | Limma/TimeCourse writer 均默认 `.05/.5`，不接收 runner 的自定阈值。本例 `.01/1` 应为 1，分别汇总为 3 和 2 | 原始统计量可以正确，summary CSV/图却与火山图、配置相矛盾。所有选择/汇总/图显式使用同一阈值对象 |
| F11 | P2 · `RNAseq_lib/limma_voom_utils.R:94–96` | `Control_vs_Control` 通过配置校验，后一次 −1 赋值覆盖 +1，实际测试负组均值；例中 1000/1000 基因显著 | 无效比较未被拦截。拒绝同组比较，并验证比较名唯一；不能将这种输出解释为差异 |
| F12 | P2 · `RNAseq_lib/tcga_utils.R:33–64`；TCGA_GEO runner 166–174 | 默认 map 含字符 gene_type，下游误将其纳入表达列，`rowMeans` 报错 | GDC 典型 schema 的衔接失败。明确使用原矩阵 sample 列，添加 build-map→symbolize 贯通测试；这项是中断而非静默错误结果 |
| F13 | P2 · `templates/WGCNA/run_analysis.R:176–181` | 配置允许 `signed hybrid`，但原样传给 TOMType 后报 Invalid TOMType | 合法声明的配置无法运行。分开校验 networkType 和 TOMType；默认 signed 路径不因本项被推翻 |
| F14 | P2 · `RNAseq_lib/narrative_utils.R:27–31,75–80` | 引用不存在的 ORA 文件实际得到“无显著条目” | 未做、失败、路径错可被写成阴性。读取 job status，成功且零结果才允许这种表述 |
| F15 | P2 · `RNAseq_lib/report_utils.R:375–399` | 复核表零行、或只保留 1/10 项且标记批准，均通过 require_signoff 校验 | “复核完整”的记录不可靠。验证既定 item_id 全集与唯一性；修复记录校验即可，不是增加用户批准步骤 |
| F16 | P2 · `templates/General/pipeline.R:699,712–741` | TF 输入为 VIPER NES，limma 的线性差值仍画为 Log2 Fold Change | delta NES=1 不代表活性翻倍。修改单位及配置命名；本项为源码量纲核对，未实跑缺少依赖的 TF 分支 |
| F17 | P2 · `RNAseq_lib/io_utils.R:233–244` | 重复 symbol 两行均值相同时，审计表两行 kept=1，实际只保留第一行；交换行顺序会改变留下的表达模式 | 来源记录与选择不一致。按真实保留行索引写报告，并保留稳定 ID；不应无条件加总所有同 symbol 行 |
| F18 | P2 · `RNAseq_lib/general_workflow.R:173–179,284–291` | 隔离状态机测试允许 thresholds 后提前 report；ORA 后报告仍不刷新且 finalize 可 completed。live workflow 中修改输入也不阻止后续阶段；重新 load 才拒绝 | report 应依赖相关结果完成，活跃会话也应核对冻结输入。该复现替换了生物计算和报告体，仅验证真实调度/缓存逻辑，**不是一次错误 HTML 或错误生物模型的完整复现** |

逐项脚本、完整输出、实际函数调用与修复建议见 [DE/设计专项](validation/2026-09-17-scientific-audit/deg/findings.md)、[通路/报告专项](validation/2026-09-17-scientific-audit/pathways/findings.md)、[专题专项](validation/2026-09-17-scientific-audit/topics/findings.md)。F18 的隔离脚本见证据目录 engine。所有夸张数值均是刻意构造的反例，不能作为旧项目误差幅度的估计。

ORA 的基准集合应与 query 的选取机会一致，GO 官方也明确要求对应的 reference list；这是 F02 的科学依据，而非为复现挑选更“好看”的背景。[GO 官方说明](https://geneontology.org/docs/go-enrichment-analysis/)

对于外显子归属计数，整个 gene 区间与聚合 exon 的长度不是同一概念；F03 要修复的是定量特征的语义对接，而不只是 TPM 列和是否等于一百万。[featureCounts 官方说明](https://subread.sourceforge.net/SubreadUsersGuide.pdf)

OS 的事件时间和删失时间有不同定义，不能无条件取两个字段的最大值并把未知状态视为存活；TCGA 的整理后端点及癌种适用建议可参考原始 TCGA-CDR 工作。[Liu 等，Cell 2018](https://doi.org/10.1016/j.cell.2018.02.052)

F19 使用出版商[原始 Table S6](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716317090-mmc3.xlsx)，附件 MD5 为 `8d2a95c9893f3fb96bfa1c39384dbee9`。仅规范细胞类型的空格、原表拼写和 NK 标签，未执行历史 gene symbol 别名迁移；因此表中的交集是原始 symbol 的精确交集。差异远不止名称或集合大小，不能将现有常量默认为原表的删减版。本轮没有测量替代 marker panel 在真实样本上的准确率，也不称其毫无生物学价值。

**各模块的合理部分与能力边界**

| 模块 | 已有可靠基础 | 尚不能自动代表的研究问题/结论 |
|---|---|---|
| General DEG/QC | 未归一化 counts 上的 DESeq2；保存 raw/shrunken LFC 与检验列；常规分组、简单配对、batch；QC 后不按显著性自动剔除样本；多阈值及 notebook/CLI 同源 | 任意临床协变量、复杂交互、联合/LRT 检验、随机效应、绝对 RNA 总量变化；固定配置不等于设计正确 |
| Limma_Voom | TMM→voom→limma，batch 纳入拟合模型；成熟方法 | 入口样本对齐/阈值/背景须先修；默认全体 50% 原始 count 过滤会丢失不平衡小组特异表达，需改为研究设计驱动 |
| ORA/GSEA/GSVA | General ORA 使用过滤后的表达背景；GSEA 保留全排名、actual overlap 与质量状态；GSVA CSV/图共享 set×comparison BH | 多方法同向不等于独立验证；不同 tier、方向和 comparison 的 BH 不等于全研究 FDR；GSVA/单基因二次检验未承接 batch，当前虽有 warning 仍需解释边界 |
| TME | 区分 counts/TPM/VST；真实 ssGSEA 调用（默认签名仍有 F19）；mouse native 与 human-reference 映射分支；覆盖率与部分等价性检查 | 分数不自动等于真实细胞比例；多算法并跑不能消除参考不匹配、marker 状态变化、成分约束；鼠转人是额外外推；部分 IOBR 方法失败时专题完成状态仍较粗 |
| WGCNA | 规范化表达、MAD 筛选；eigengene/kME 的历史实现问题已修；缺失 trait 采用有效 n；README 已提示样本数边界 | Pearson 相关不等于调控机制；缺协变量调整的 module-trait 推断、全矩阵 FDR、重采样稳定性/独立队列 preservation。作者建议至少约 15、尽量 20 以上样本，本项目已有提示，不应误报为未提醒 |
| TimeCourse | Mfuzz 描述性轨迹；raw counts 的加性 time-vs-baseline Wald；拒绝当前不支持的 interaction | 不是处理×时间的动态差异模型；按 time 均值聚合会掩盖相反的处理轨迹；并未全面支持不规则纵向/随机效应/样条/LRT |
| TCGA/GEO/生存 | 本地矩阵、基础 Tumor/Normal DEG、KM 和连续表达 Cox helper | runner 的 DEG 固定 `~condition`，多基因 Cox 不是临床协变量调整；缺 PH 诊断、缺失/事件量/验证集契约；GEO 第一 ExpressionSet 与 TCGA barcode 下游不构成一般 GEO 适配；不能据此称独立预后因子 |
| 图、报告、来源与交付 | portable export、manifest、状态记录、冻结本地注释；GSEA 不把 NES 正负直接写为激活/抑制 | 文件存在不等于科学完整；图文必须读取唯一统计表与精确来源；某些网络图仍 silent try；记录 runtime 不等于可以恢复同一环境 |

**值得保留、但需要讲清的统计选择**

1. `padj < α` 再筛 `|估计 LFC| > δ` 是常见候选筛选；它不是检验“真实效应超过 δ”。本轮同一拟合得到 69 个候选，而直接最小效应检验为 1 个，二者假设不同，不能据此说另 68 个是假阳性。需要最小效应推断的项目应显式使用相应检验；普通候选模式可保留。
2. General 可以拟合 `~batch*condition`，但当前简单 condition contrast 表达的是参考 batch 的效应。构造数据中该效应为 2.2338，跨 batch 等权平均为 0.0970；问题是缺少估计目标声明，不能把参考层结果写成总体效应。未实现完整 contrast 接口前应限制或明确拒绝此类公式。
3. `blind=TRUE` VST 适合不借助分组的 QC；大量真实差异时直接复用于后续评分可能压缩信号。QC 和基于已拟合设计的下游变换应有清楚选择。counts 主模型没有因此变成在 VST 上做 DESeq2。

这些区别都见 DESeq2 当前官方说明；它仍明确支持规范 count matrix 输入、配对设计、交互与阈值效应检验，说明这里主要是**模板接口覆盖问题**，不是 DESeq2 方法过时。[DESeq2 官方 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

模型宜保持稳定唯一 gene ID，symbol 用于注释。当前 symbol-first、最高平均表达代表行的策略有损，但简单改成求和也不普遍正确，必须先确认 rows 是 gene、transcript 还是重复注释。

输入范围虽然从矩阵开始，仍应支持或明确拒绝上游产生的规范 estimated-count/length-offset 对象。当前严格整数 gate 对 featureCounts/HTSeq 路径合理，却未覆盖 tximport/tximeta 的完整交接；不要把任意小数矩阵 round 后送入模型。[tximport 官方说明](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)

**先进性应如何完善**

现有 DESeq2、voom、ashr、GSEA、GSVA、WGCNA 的发表年份不构成“落后”证据；使用当前维护包、明确假设和正确验证更重要。General 的共享执行与复用机制是实质改进。下一阶段应以科学问题决定增强路径：

| 优先增强 | 具体用途与验收标准 |
|---|---|
| 统一 metadata、design、contrast 对象 | 将 sample ID、独立单位、配对、协变量、系数/对比权重传到所有数值与图表；以乱序、混杂、缺列、交互的反例验收 |
| 有需要时增加复杂重复测量方案 | 多次测量/多个随机效应超出简单固定配对模板时，可评估 dream；用模拟与已知设计对比确认，不默认每项目启用。[dream 官方说明](https://bioconductor.org/packages/release/bioc/vignettes/variancePartition/inst/doc/dream.html) |
| 表达特征与统计家族完整性 | 稳定 ID、tximport 交接、testable universe、明确最小效应检验与多阈值探索边界 |
| 通路层与主设计一致 | 优先补协变量调整的 score 模型；需要保留基因相关性时评估 CAMERA/ROAST，表达选择偏差明显时评估相应敏感性方案。[limma 官方手册](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf) |
| 共表达和 TME 的可验证性 | 增加稳定性/保留性、参考适配和独立样本验证，不把多个工具相似输出当作准确率；WGCNA 官方也强调样本数、异常来源与网络设定。[作者 FAQ](https://edo98811.github.io/WGCNA_official_documentation/faq.html) |
| 可恢复环境与参考 bundle | 当前安装器追随 R/CRAN/Bioconductor/GitHub 更新；固定兼容版本并实际在干净环境恢复，参考库用来源、版本、哈希锁定。runtime 清单只是记录 |

不建议现阶段靠增加算法数量来提高“先进性”，也不需要把单细胞、全部多组学、预测建模或上游 FASTQ 流程都塞进本库。

**为什么已有测试会全过**

现有测试有真实价值，包括 FPKM 按列归一化、ssGSEA 算法一致性、WGCNA kME 和有效 n、GSEA 质量、General 衍生/导出。但它们更擅长保护已经见过的实现问题，尚未覆盖接口组合与科学真值层面：

- build_id_map 与 symbolize 分开通过，未把带 gene_type 的默认输出串起来。
- ssGSEA 输出与同一内置集合直接运行 GSVA 一致，只验证了算法调用，没有与引用原文的签名逐项核对；这正是 F19 未被发现的原因。
- 图形“能生成 PDF”的检查未核对 BH 标注；默认阈值测试未改变配置后比对所有汇总。
- 时间序列测试拒绝了 interaction，却没检查显式配对列缺失后实际拟合什么。
- 当前六 demo 中 TME 关闭部分外部算法，TCGA/GEO 关闭下载；不能据其完成判断这些分支完整。
- CI 运行 unit、notebook 语法检查与六 demo，没有把当前 clean-kernel General 一致性测试作为必跑项。
- 没有已执行的、跨多次模拟/独立公共 benchmark 的 FDR、功效、覆盖率、稳定性标尺。本轮反例发现错误、正向案例核对公式，都不等于完成这种性能验证。

应补充三类验收：**配置经真实 runner 后仍保持语义；图/表/报告与唯一数值表一致；在明确的已知真值和不适用场景下表现符合预期。** 1283 是断言数量，不是独立科学验证场景数量。

**建议实施顺序与完成标准**

1. **先修科学参考、数值与归属问题。** 优先处理 F19 和 F01–F08，并同步修 F09/F10 这类经常进入总结的错误。验收是原始参考逐项对齐、上述反例转为正确结果或明确拒绝，不是只增加文字提醒。
2. **统一跨模板契约。** 解决剩余配置/来源/报告问题；从一份样本表、模型与阈值对象驱动所有模块，收窄未支持的设计；把“执行完成、没有结果、不适用、失败”落实到任务和图件。
3. **补贯通与科学基准测试。** 纳入命名乱序、不平衡分组、空集合、非默认阈值、错误长度、重复患者和缺失配对列；General notebook/CLI 加入 CI。随后用设计明确的模拟与公开基准评估统计表现，保留独立公式复算。
4. **再扩展统计深度。** 根据真实项目需求选择复杂纵向、临床协变量、score-level 模型和网络/TME验证；同步锁定环境与参考。不以默认全运行所有方法作为全面性的替代。

**对旧项目的含义**

不能再笼统保证“标准 lib 不会产生不准确结果”。也不需要立刻把所有旧项目全重跑。先核对使用的 backend 版本、模板、分组向量、最终公式、TME 长度来源、ORA 背景、阈值、比较名和报告来源：

- 普通加性设计、正确对齐的 General counts→DESeq2 主结果，没有因 F01/F03/F04/F07 自动失效；本轮未发现该普通核心路径的 DESeq2 数值公式错误。
- 报告 ORA 混入、阈值概要或共同基因错误，通常可从保留的原始模型/表重新导出，不必重拟合所有基因。
- 样本标签、独立单位、模型、TPM 输入、免疫签名或 ORA 背景确实错误时，则需要重算对应模型/模块，并沿引用关系更新图文。
- 202608ZJF 或其他具体项目是否触发这些问题，本轮没有逐项检查，不作新的项目级结论。

当前最值得投入的是把已有方法的设计、输入、统计结果和解释贯通并验证。完成这些修复后，项目会更接近可以稳定复用的科研分析基础设施。
