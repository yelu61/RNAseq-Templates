# RNAseq-Templates：输入、实验设计、DESeq2、limma-voom 科学审计

日期：2026-09-17。范围：io_utils.R、data_utils.R、deg_utils.R、design_utils.R、batch_utils.R、limma_voom_utils.R；General input/qc/model/thresholds；Limma_Voom runner/config。

本审计直接读代码，未调用任何 skill，未修改仓库或真实项目。所有脚本与结果在 `/tmp/rnaseq-audit-20260917-deg/`。没有用测试通过替代统计审查，也没有将此前已修复问题当作现存问题。

仓库绝对根路径：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates`。

## 当前可复现缺陷

### 1. [P1] Limma_Voom 忽略命名分组/批次向量的样本名，可静默反转差异方向

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/run_analysis.R:126`（126–127：factor(GROUPS) 后直接建模）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/config.R:31`（31–34：承诺命名向量会自动按样本对齐）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/limma_voom_utils.R:114`（114–128：设计函数同样没有样本名对齐）。

触发：GROUPS 或 BATCH_VECTOR 具备正确样本名称，但元素顺序与表达矩阵不同。现有 validate_sample_design 只检查组名集合/长度，未对这个向量排序；factor/limma 依位置使用行，产生正确计算、错误样本标签的统计。

证据：`Rscript /tmp/rnaseq-audit-20260917-deg/reproduce.R`，节 A/A2。
- 8 个样本，4 Control、4 Treatment。将带名 GROUPS 的元素逆序，样本名-组别关系仍正确。
- 验证函数通过；实际 counts→edgeR过滤/TMM→voom→limma 路径：g1 的 LFC = **-2.818415**；按样本名对齐后 = **+2.818415**；两边 padj = **6.625055e-56**。
- 直接线性模型补充例中 50/50 个信号基因反向。

影响：改变主 DEG 方向、基因集上下调分组和所有解释；批次错配还可改变效应、方差和P值。不是一般目录问题。

最小修复：在 countData 建好后，以 `colnames(countData)` 为唯一顺序，对 GROUPS/BATCH_VECTOR 调用已有 align_to_sample_order；此后的设计、过滤、保存、绘图全部使用对齐后的向量。增加 runner 级逆序命名向量回归测试。General 非配对 colData 主模型已有按名对齐，不应将此缺陷泛化至全部 General。

### 2. [P1] Limma_Voom ORA 背景包含未进入差异检验的低表达基因

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/run_analysis.R:133`（133–139：经过 prepare_dge_for_voom 过滤的 dge/v 进入模型）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/run_analysis.R:179`（背景却取未过滤 countData）。

触发：低表达过滤实际删除了有 GO/KEGG 注释的基因；该背景基因仍会参与超几何分母，而永远没有机会成为 DEG。

证据：reproduce.R 节 D。真实 prepare_dge_for_voom 将 1000 行过滤为 100 行；一个通路包含其中10个可检验基因，20个DEG中4个属于该通路：
- 当前背景 N=1000：P = **2.273023e-05**。
- 可检验背景 N=100：P = **0.1095719**。
超几何计算为 exact `phyper(4-1,10,N-10,20,lower.tail=FALSE)`。这是路径+精确概率的最小例，不声称对真实项目做过富集重算；GO/KEGG实际背景还会与注释集合求交，因此额外900个基因须有相应注释才出现该影响。

最小修复：从 dge/v 或当前 comparison 的可检验结果构造 universe；保留映射报告与背景ID文件；固定注释集后测试剔除低表达基因不会留在ORA背景。对padj/nominal阈值还应明确是否以可用pvalue或padj定义资格。

### 3. [P2] Limma_Voom 概要 CSV/图使用硬编码阈值，违反项目配置

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/limma_voom_utils.R:145`（145–153：write_limma_results 内调用 summarize_limma_deg 默认 .05/.5）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/run_analysis.R:140`（未传 DEG_PADJ_CUTOFF/DEG_LFC_CUTOFF）。
- 同 runner 151、162、189、292–300 则使用用户阈值。

触发：配置不是默认 padj=.05、LFC=.5。

证据：reproduce.R 节 B，配置 .01/1 的三基因例，概要输出 3 个DEG，依配置实际应为 1 个。该错数会进入 DEG_summary.pdf；文本摘要、火山图和ORA则可能正确，从而同一run互相矛盾。

最小修复：write_limma_results 显式接受并转传阈值，或仅负责原始表导出，由runner统一调用摘要；测试非默认阈值，并保存阈值定义列。

### 4. [P2] Limma 同组对比不会拒绝，实际变成“负组均值 vs 0”检验

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/limma_voom_utils.R:94`（94–96：treat先赋1，同名ctrl再覆盖为-1）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/Limma_Voom/config.R:84`（仅检查长度和组是否存在）。

触发：误写 `c('Control_vs_Control','Control','Control')`。这是配置失误，但现有校验明确通过并产出看似正规的显著结果。

证据：reproduce.R 节 C，1000个普通表达基因中 **1000/1000 padj<.05**；g708 LFC=-8.195085。这不是零对比。

最小修复：共同比较校验中拒绝 numerator==denominator，并验证比较名唯一。不要以相加替换覆盖后继续做零对比；这种输入应立即失败。

### 5. [P2/来源准确性] 重复 symbol 均值相同时，审计表将所有并列行标成 kept，实际仅留一行

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/io_utils.R:233`（233–236：kept用 x==max(x)）。
- 同文件 242–244：排序后 !duplicated 只保留首行。

证据：`Rscript /tmp/rnaseq-audit-20260917-deg/general_checks.R` 节 C，两行X分别为C=100,T=10与C=10,T=100，均值同为55。Duplicated_gene_symbols.csv两行均kept=1；实际只有第一行。交换输入行顺序，X方向随之反转。

最小修复：审计表使用与实际选择一致的行索引，并带原始稳定ID。数值层面的重复symbol策略属于下面的方法边界；不应无条件把任意重复symbol行加总。

### 5b. [P2] General overlap 丢弃零 DEG 比较，使共同基因 CSV 变成非空比较子集的交集

位置：
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/deg_utils.R:382`（382–384：零长度集合直接不进入sets）。
- `/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/General/pipeline.R:526`（526–535：对剩余sets做全部交集并写common_genes.csv）。

触发：任一tier/direction至少两个比较非空，另一个配置比较为零DEG；前两者有共同基因。并非只影响DEFAULT_THRESHOLD，所有tier的sig/up/down均使用此路径。

证据：`Rscript /tmp/rnaseq-audit-20260917-deg/overlap_check.R`，脚本执行真实general_stage_code$overlap（仅两个绘图函数被stub，集合计算与CSV写入为原代码），standard tier包含A_vs_C={G1}, B_vs_C={G1}, D_vs_C={}，真实产物 `overlap-stage/3-Visualization/standard/DEG_overlap_sig_common_genes.csv` 写入G1且status=completed；三比较交集应为空。全无down-DEG时，当前状态为not_applicable并给出“Fewer than two comparisons”，实际配置有3比较。

影响：以为是所有配置比较共同DEG时会得出错误生物学共享结论，空比较从UpSet/Jaccard中消失也隐藏了重要的阴性信息。

最小修复：build_deg_gene_sets始终保存每个comparison的命名集合，包括character(0)；统计交集和状态使用完整比较范围；若绘图工具不支持空集，仅在展示层明确省略并标记，不能改变数值交集。为“3比较含1空”“所有比较为空”和“仅1非空”增加回归。

## General 主线的方法边界与设计改进（与上面确定缺陷分开）

### 6. “P值显著 + |估计LFC|>阈值”不等于检验真实效应超过阈值

位置：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/deg_utils.R:66` 与 `:128`（128–137）；默认config64以 raw LFC 做筛选，shrunken LFC也可选。

当前原始P值测试 LFC=0；THRESHOLD_GRID 的log2fc只是后续估计值筛选，不是 DESeq2 results(lfcThreshold=...,altHypothesis='greaterAbs')。这是一种常用候选筛选策略，并非把DESeq2公式写错；但不能把其padj解读为“真实效应至少两倍”的错误发现控制，基于数据再按效应量选择的子集也不能简单继承原BH集合的保证。

证据：general_checks.R节B，同一计数数据与同一拟合，点估计 |LFC|>1+padj<.05选 **69** 个；正式检验 |trueLFC|>1 仅 **1** 个。应在阈值表/报告明确estimand；若科研问题需要最小效应检验，增加显式可选接口，默认候选筛选可以保留。不要将“69 vs1”宣称为68个假阳性——两者测试不同假设。

### 7. General 接受公式，但提取器只能做简单 condition 水平差

位置：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/templates/General/pipeline.R:25`（25–42 colData只有sample/condition/pair_id/batch）；`:120`；`RNAseq_lib/deg_utils.R:66`。

普通 `~ condition`、`~ batch+condition`、`~ pair_id+...` 的条件系数是有效入口。任意年龄、性别、连续协变量尚无统一metadata表入口；仅在config写AGE之类变量不会进入colData。不存在通用 numeric/list contrasts、LRT、交互项联合检验接口。

更隐蔽的边界：`~ batch*condition` 可以用已有batch字段正常拟合，但 `c('condition','T','C')` 提取的是参考batch的simple effect，不是跨batch的总体/平均效应。

证据：general_checks.R节A，参考batch真实LFC+2，另一batch-2。helper输出g1 LFC **2.233772**，等权batch平均效应为 **0.09696161**、padj **0.9993887**。两者在各自定义下都可正确，问题在模板没有让使用者声明/展示这些estimand差异。最小改进是对未支持交互公式明确报错/限制，或建立完整对比对象、系数和权重导出。不能仅展示“允许编辑DESIGN_FORMULA”就宣称一般多因素设计已覆盖。

### 8. 输入原点是矩阵仍需承接上游定量契约：fractional counts/offsets 尚未支持

位置：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates/RNAseq_lib/io_utils.R:220`；`RNAseq_lib/data_utils.R:613`；`templates/General/pipeline.R:93`。

对真正featureCounts/HTSeq整数计数，当前拒绝TPM/FPKM进入DESeq2是正确保护。Salmon/RSEM/tximport得到的gene-level estimated counts可含小数，且可能需要gene/sample effective-length offsets；现有统一integer gate直接拒绝并暗示非整数一定是TPM/FPKM。上游处理在Upstream-Pipelines不意味着这些量的统计契约不必在下游入口保留。

改进应是明确声明本入口当前仅支持哪类未归一化整数计数，以及支持规范tximport/tximeta衍生对象/长度偏置信息的可选下游入口，而不是静默round任意矩阵或把FASTQ处理挪进本项目。此为当前能力缺口，非现有正确整数counts结果都错。

### 9. Symbol-first 且 max-mean 去重是有损、数据依赖的特征选择

位置：`RNAseq_lib/io_utils.R:228`（228–244）、`RNAseq_lib/data_utils.R:91`、`:508`、`:868`。General默认GENE_NAME_COL=gene_name；删除空symbol并只留一个最高平均表达的特征。

若上游rows是不同稳定基因ID却映射同一symbol，这会丢弃被删特征的表达、效应和检测资格；若rows是转录本则保留一条更不能等同gene总量。它是一种明确的代表行策略，在特定数据可接受，但不应作为无条件“标准基因级汇总”。并列例见缺陷5。

建议模型保持稳定唯一gene ID，symbol作为注释；下游通路映射再按明确策略去重，报告未映射、一对多和丢弃比例。已有保留重复报告是正向，但缺少稳定ID让恢复来源困难。

### 10. Limma默认50%样本原始count过滤对多组/不平衡设计过严

位置：`RNAseq_lib/limma_voom_utils.R:25`（25–27）、`templates/Limma_Voom/config.R:53`。

在edgeR filterByExpr外额外要求至少全样本50%达到MIN_COUNT。两组平衡时常合理；两组不平衡或3组以上时，真实小组特异基因可能全被丢弃。

证据：reproduce.R节E，2 vs6样本，gene h1在小组两个样本均100、另组全0。edgeR过滤保留；模板默认删去。代码与现有说明一致，故列为默认策略改进而非隐藏实现bug。建议默认只用design/group-aware CPM过滤（MIN_SAMPLE_FRAC=0），全样本fraction作为明确可选附加过滤，并报告按组检测模式。

### 11. blind=TRUE VST复用与独立PVE诊断的解释边界

位置：`templates/General/pipeline.R:94`；下游使用同一vsd_mat做GSVA/TF；`RNAseq_lib/batch_utils.R:62`（62–75）。

blind=TRUE用于无监督初步QC有依据，但在大量基因真实差异时，忽略design估计变换的dispersion可能压缩后续信号；用于后续分析可另存使用拟合设计的blind=FALSE VST。不是DESeq主检验被替换成VST上的t检验。

Batch_PVE是每个PC分别对batch或condition做单变量ANOVA得到的边际R²，不是经另一因子调整后的独立方差贡献。混杂时两者可以都接近100%，不可相加或解释为“批次解释X%、处理独立解释Y%”。建议重命名为marginal association或输出模型调整后的估计及混杂检查。

## 科学正项

- 主DESeq2路径直接将非负整数counts与设计交给DESeq2负二项模型，而非在TPM/VST上拟合DESeq2；显式保存原始LFC、shrunkenLFC、SE、stat、pvalue、padj。
- 默认padj筛选、raw LFC用于调用、shrunken用于补充比较，避免把收缩效应与原始效应混为一列。
- 普通成对设计保留额外batch协变量；排除样本后检查配对完整性；对批次遗漏给予明确提示；Limma将batch放在正式模型而不是先removeBatchEffect再冒充独立样本检验。
- 用DESeq2统计量或limma t值进行有方向rank-based GSEA；General GSEA不依赖DEG阈值，因此不同阈值不会重复改变rank计算。
- General多阈值输出明确区分nominal与adjusted阈值，选中表与全量marked表分开，状态记录区分空结果和失败。
- General notebook与CLI共享实现是防统计漂移的真实改进，但Limma等其他入口仍需同级的科学契约检查。
- FPKM按列库大小进行归一化的历史循环问题当前代码已修复；不得再列为现存bug。

## 对先进性和全面性的有限结论

DESeq2、limma-voom、ashr仍是主流、稳健的统计基线；“发表年份早”不构成落后证据，也不需要为了先进性堆新算法。当前更缺的是设计表达、输入契约、特征映射、检验目标、默认过滤策略和跨入口一致性。主线已能承载常规独立样本、简单配对、批次协变量分析；不宜宣称已覆盖任意重复测量、随机效应、异质人群多协变量、复杂交互/联合检验、变化的有效转录本长度、或绝对表达变化的识别。

值得分阶段补充：结构化metadata+design审计；明确contrast估计目标与可估计性；可选最小效应检验；上游估计counts+offsets承接；稳定ID保留；QC敏感性分析；复杂重复测量可选dream/voom流程。它们是科研需要驱动的扩展，不是全部设为每项目默认运行。

## 复现与未测试项

已运行：

```sh
Rscript /tmp/rnaseq-audit-20260917-deg/reproduce.R
Rscript /tmp/rnaseq-audit-20260917-deg/general_checks.R
Rscript /tmp/rnaseq-audit-20260917-deg/overlap_check.R
```

三脚本最终exit0；结果见同目录.log。环境R4.6.1，limma3.68.4，edgeR4.10.1，DESeq2 1.52.0。没有从头重跑实际ZJF或任何真实项目；没有全面重跑suite（根代理负责）；没有对真实GO/KEGG背景做独立富集数据库复算；GSVA/TF/TME/Timecourse/TCGA/生存/WGCNA由其他审计范围处理。

已经查阅的权威来源，供根代理整合：
- DESeq2当前vignette：https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
- DESeq2 results参数说明：https://bioconductor.org/packages/release/bioc/manuals/DESeq2/man/DESeq2.pdf
- edgeR filterByExpr及最小组样本规则：https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf

注意来源派生文本限制：DESeq2 vignette工具wordlim200；上面主要内容来自本地代码和独立实验，不是来源逐段翻译。最终引用方法声明应精简并贴近支持它的来源。
