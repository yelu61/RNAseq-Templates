# RNAseq-Templates 科学修复与验收 · 2026-09-17

实施依据：[修复前审计及 F01–F19](SCIENTIFIC_AUDIT_2026-09-17.md)，基线
`b28bc394e1c1ea30b8b984046826c0c5b3cada2e`。本轮没有读取或调用 SKILL.md，
没有修改真实项目的输入或结果；保留原审计反例，另存修复证据。

**当前结论：19 项已识别缺陷均已修改；主要数值路径有针对性回归与实际贯通证据。
这不等于所有方法都完成了外部科学验证。** 模拟揭示了当前 DESeq2 设置在指定
小样本模型中的轻度 FDR 偏高；新机器环境恢复仍有系统依赖障碍。这两项均保留为
明确限制，没有通过改变阈值、删除反例或降低检验要求将其隐藏。

## 1. 优先修复的科学参考、数值和归属问题

| 审计项 | 已实施行为 | 核验方式与边界 |
|---|---|---|
| F19 免疫签名 | 用出版商原始 S6 的 28 组/782 个基因替代旧内置 panel；冻结文件、出处与 hash；禁止静默变更 | 回归逐行对照原始 workbook 的三列与 TSV，再校验 loader、组数及基因归属；没有宣称单独验证了真实细胞比例 |
| F01 样本对齐 | Limma runner/notebook 的命名 GROUPS/BATCH 均按 counts 列名重排，拒绝缺失/额外样本 | 执行两个入口的真实输入/模型片段，逆序注释后 LFC 与 P 值不变 |
| F02 ORA 背景 | 每个比较以实际被检验且有可用调整 P 的基因构建背景，保存资格与映射 | 真实 runner/notebook 富集准备路径排除预过滤和 NA padj 基因；不依赖在线 API |
| F03 TPM 长度 | 默认要求匹配计数定义的长度列；错列名直接停止；区间长度必须明确 opt-in | 等长度特征返回相等长度；错列拒绝，即使允许 interval 也不回退；不把 gene span 当 exon 长度 |
| F04 重复测量 | 显式声明但缺失的 subject/batch 变量停止；保存实际模型、样本与独立单位 | 真实配对 DESeq2 拟合及缺变量反例；固定受试者效应不等于任意纵向混合模型 |
| F05 TCGA OS | 生存者按有效随访删失，死亡者按死亡日期；未知/矛盾/无效记录排除并留表；重复患者需明确样本选择 | 事件、删失、死亡后随访、缺日期、未知状态、重复患者均有回归；没有联网重新下载 GDC 队列 |
| F06 TME 校正 | 每个方法的全部 feature × comparison 生成一份校正统计表；组合图、单图及重绘共用 | 手算 BH、检查真实图层；General MCP-counter/xCell 等也补齐统计和可视化；算法层用固定输出测试时已明确标识 |
| F07 配对置换 | 对内符号翻转，保留配对交换假设；限制穷举规模；配对效应量明确为 Hedges gz | 原反例改为 2^6=64 种排列、P=0.03125；不再枚举独立分组924种 |
| F08 报告归属 | ORA 按精确文件名定位比较，保留 source/comparison 字段 | `A_vs_C` 不再吸收 `B_A_vs_C`；Rmd/Qmd 同步，实际 Rmd HTML 渲染通过 |
| F09 空集合 | 统计交集保留全部命名空集合，保存集合大小；UpSet 的显示省略不影响交集 | 实际 General overlap stage 对 `{g1},{g1},{}` 输出空共同基因表 |
| F10 非默认阈值 | Limma、TimeCourse writer 与 notebook 显式传递项目阈值 | 非默认阈值下，汇总计数与实际筛选一致 |
| F11 无效比较 | 拒绝同组比较和重名比较，限制为当前实现可正确解释的加性条件对比 | 原“负组均值”反例被拒绝；另校验公式、秩及残差自由度 |
| F12 GDC 表达列 | 仅取原始矩阵样本列进行 symbol 去重 | build-map → symbolize 贯通，gene_type 不再进入 rowMeans |
| F13 WGCNA TOM | 分开 NETWORK_TYPE/TOM_TYPE，signed hybrid 默认使用支持的 signed TOM | 实际构网调用；保留旧输出目录保护先于分析参数验证 |
| F14 阴性叙述 | 缺失文件/失败/未做/不适用与成功零结果分别表述 | 不存在的 ORA 文件不再产生“无显著条目” |
| F15 复核完整性 | 复核表必须覆盖规定 item_id 全集且唯一 | 空表、缺项、重复均被拒绝；未新增用户审批流程 |
| F16 TF 单位 | 输出 activity_difference 和 VIPER NES difference；配置改为 TF_ACTIVITY_DIFF_CUTOFF；旧名提示弃用 | 源码/语法及共用线性建模逻辑验证；本机无 dorothea/viper，未执行完整 TF 分支 |
| F17 重复 symbol | 根据实际保留行索引标记 kept，而非均值相等即全部标记 | 并列均值、行序和保留状态回归；未无条件合并同 symbol 特征 |
| F18 缓存/顺序 | report 等待所有相关阶段；运行前后检查输入/配置/代码/参考 hash；状态原子保存 | 提前报告被拒绝、修改 live metadata 后拒绝继续；完整 notebook/CLI、派生 run 与结果导出通过 |

主要回归文件为 `tests/testthat/test-limma-runner.R`、
`test-topic-scientific-contracts.R`、`test-topic-notebook-contracts.R`、
`test-pathway-models.R`、`test-general-scientific-contract.R`、
`test-general-tme-contract.R` 及已有报告、叙述、设计、IO 测试。
实际证据集中在 [validation 目录](validation/2026-09-17-scientific-fixes/README.md)。

## 2. 跨入口的样本、模型、统计和状态契约

General/Limma 新增权威样本表入口，CSV/TSV 的 ID 原样保留（包括前导零），
严格匹配并按表达矩阵排列。General 从这一表生成 condition、batch、pair_id
和其他协变量，冻结实际样本、设计矩阵与对比权重。专题流程保留符合其数据来源
的 metadata schema；例如 TCGA 的患者临床表不强行伪装成独立样本分组向量。

General 的 GSVA、单基因、TME 和 RunReview 衍生分数：只有 condition/pair_id 时
保留原有明确配置的独立/配对检验；存在其他协变量时使用同一加性固定效应设计。
输出 adjusted score difference、SE、95% CI、P、校正 P 和公式。与独立 `lm()`
逐项比较，并验证打乱 metadata/矩阵列序不改变结果。这里没有经验贝叶斯收缩，
也不把 VST/score 差值称为基因表达 fold change。

DEG、ORA、多阈值图件继续由统一阈值对象驱动；每份 score 统计表在全部特征 ×
请求比较范围内校正，图件复用该表。TME 分数方法只标 Score，CIBERSORT/EPIC
才使用 fraction 和比例堆叠图。无 ssGSEA 匹配签名、空输出、禁用及失败具有明确状态。
GSVA/单基因图实看后增加了多行标签间距、方向和调整 P 标识，避免反向比较标签重叠。

Limma、TME、TimeCourse、TCGA/GEO、WGCNA notebook 已同步，General 继续调用唯一
阶段实现，RunReview 的 R/ipynb 代码顺序一致。没有为真实项目另复制一套分析脚本。

## 3. 实际执行的验收与基准

- 最终全套回归：**1,680 PASS、0 FAIL、4 WARN、0 SKIP**。4 条为已有 UpSetR
  和 TME melt 中的上游弃用提示；没有将失败转成跳过。
- 10 本 notebook 与20个共享 R 文件语法通过；专题核心调用在回归中真实执行，
  不声称所有专题 notebook 均完成了真实数据的干净 kernel 全流程。
- General 实际干净 R kernel/CLI：1500基因、6样本、打乱的配对 metadata、
  正反2比较、adjusted/nominal/zero 3阈值；DE/VST/GSVA/ORA/GSEA 数值一致，
  36个 ORA 任务明确结束。HTML 由 Rmd 实际渲染；零结果派生 run 保留父级字节，
  导出包移动后链接和校验和有效。相关检查已加入 CI；GitHub 的实际运行状态单独确认。
- Notebook 的富集小数据 fixture 存在 showCategory 缩减、qvalue 无法估计、
  GSEA P 小于 eps 下限等上游提示；见 `notebook-warnings.csv`。未以 NA qvalue
  代替 BH，也未把截断 P 解释为更精确数值。这些警告不会因软件测试通过而消失。
- 绘图抽查：General GSVA、单基因，以及 TME MCP-counter 箱线图与热图已实际查看。
  代表性预览在证据目录；不是所有图件的逐页视觉验收。

科学基准脚本为 [`tests/benchmark_science.R`](../tests/benchmark_science.R)。
固定 seed，每情景100次重复、1000基因、20%真实差异且上下调平衡，
三情景共600次拟合；每个方法采用其实际过滤/归一化/检验路径。
以 padj<0.05 定义发现，不加观测 fold-change 筛选。

| 情景 | DESeq2平均FDP〔95% Monte Carlo区间〕 | limma-voom平均FDP〔95%区间〕 | DESeq2 / limma power |
|---|---:|---:|---:|
| 平衡6+6 | 6.11%〔5.75–6.48%〕 | 3.78%〔3.44–4.12%〕 | 77.49% / 70.75% |
| 不平衡8+4 | 5.74%〔5.32–6.17%〕 | 3.55%〔3.19–3.90%〕 | 71.31% / 63.36% |
| 部分批次混杂8+8、模型调整 | 5.87%〔5.50–6.24%〕 | 3.94%〔3.62–4.26%〕 | 78.10% / 73.12% |

未观察到已发现真实差异基因的方向错误。**DESeq2 在这三个特定模拟总体中的
轻度 FDR 偏高持续存在，不能宣称名义5%在所有设计中严格成立。** 这不是本轮
实现出错的证据，也不是改换方法或调阈值直到“通过”的理由；应保留方法选择、
样本量/离散度及稳健性边界。100次包括初步20次，是扩大同一模拟，非独立复制。

公开 pasilla 数据：14599输入基因、8148保留、7样本，`~ type + condition`。
helper 与独立原生 DESeq2 拟合的8列（原始效应/SE、stat、P、padj及ashr收缩等）
**最大绝对差异均为0**。公开数据没有真阳性标签，只支持数值一致性；统计表现
来自上述模拟，未完成 SEQC/ERCC 等外部真值基准。独立基因NB模拟不覆盖隐藏
混杂、基因相关、极端异常值、广泛组成偏移、重复测量或通路/TME/网络的真实准确率。

## 4. 统计深度、环境与后续边界

本轮扩展到有实际用途的协变量 score 模型、严格患者级端点、重复测量设计约束和
参考固定。任意复杂纵向/交互/混合效应模型、临床预测验证、网络稳定性和 TME
实验真值验证仍应按真实项目预先定义；没有默认全运行所有方法来替代这些设计。

[环境记录](../environment/README.md)固定356个已安装 R 包的依赖闭包和 notebook
组件，冻结原始 S6，运行时校验参考。**隔离恢复尚未通过**：实际新库恢复推进到
edgeR 源码编译，但宿主 R 的配置依赖不存在的 `/opt/gfortran/lib`，链接失败。
已保存日志；没有擅自修改全局工具链。dorothea/viper 未安装、Quarto 路径及
在线 GDC/IOBR/reference 获取未做完整贯通。

## 5. 真实项目迁移

升级时固定新的 backend commit 并新建 run。只按实际触发条件复核旧结果：
命名注释错位可能影响 DEG 方向；错误长度影响依赖 TPM 的模块；默认旧免疫panel
需明确重新计算 ssGSEA；错误端点/重复患者影响生存推断；背景、统计标注及归属
问题影响相应 ORA/图/总结。普通 General counts→DESeq2 主结果不会因为这些
独立模块的修复就全部失效，但本轮也不替任何旧项目签发“全部正确”的结论。

本轮保存了原始审计、修复源码、验证日志和基准，不覆盖202608ZJF或其他真实项目。
