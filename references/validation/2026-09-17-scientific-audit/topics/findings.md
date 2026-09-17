# 专题科学性审计：TME / WGCNA / TimeCourse / TCGA_GEO

日期：2026-09-17。只读源码基线：`b28bc394e1c1ea30b8b984046826c0c5b3cada2e`。未读取或调用任何 SKILL.md，未修改仓库及真实项目。本文由专题子任务提供给根审计整合。

源码根目录：`/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates`。

本文区分三类证据：实际函数/模型最小复现；由当前调用链可确定的缺陷；科学适用范围和缺失能力。不存在“所有旧结果有错”的推断。

## 已复现的当前问题

### T1 — P1：默认 count→TPM 把基因组跨度当作表达特征长度

- 位置：`RNAseq_lib/data_utils.R:570-578`；`RNAseq_lib/tme_utils.R:107-124`；`templates/TME/config.R:34-41`、`templates/TME/run_analysis.R:191-207`。General 默认同样采用此路径，由主审计另行定位。
- 触发：普通 exon/gene-level RNA-seq count 表带 `gene_start`/`gene_end`，没有指定有效长度列。默认 `GENE_LENGTH_COLUMN=NULL`。甚至显式填写的长度列不存在时，也会悄悄走坐标 fallback。
- 确定影响：端点差计算包括内含子。若上游计数按外显子归属，这个长度和计数的特征定义不同；生成的 TPM 内部基因比例发生系统性偏差，继而进入 CIBERSORT/EPIC 等去卷积与依赖基因排序的评分。主 DESeq2 原始 count 模型不经这个 TPM 路径，不应泛化为主 DEG 必然错。
- 最小例证：两基因外显子长度均1000bp，基因组跨度分别1000/100000bp，S1 counts均100；明确使用外显子长度得到500000/500000，而默认得到990099.01/9900.99；A/B比例从1变100。S2 counts200/100，对应比例从2变200。错误显式长度列名也产生同样 fallback。
- 复现：`reproduce_tpm.R`，输出 `reproduce_tpm.log`。
- 建议：要求声明与上游计数定义一致的长度来源（例如 featureCounts 的聚合外显子长度；量化器基于转录本的表达与有效长度应保留其原始契约），指定列缺失直接报错。基因组跨度只有在实际计数特征就是整个区间且用途明确时才允许显式选择，不能默认当作 RNA 转录长度。输入到此项目从表达矩阵开始的范围完全足够，不需把比对流程搬进来。
- 方法依据：[featureCounts 官方说明](https://subread.sourceforge.net/featureCounts.html)明确区分 exon feature 与 gene meta-feature，并按 gene_id 聚合；[tximport 官方说明](https://bioconductor.org/packages/release/bioc/manuals/tximport/man/tximport.pdf)区分 abundance/counts/平均转录本有效长度。上述100倍为构造示例，不能直接作为任何真实项目误差的估计。

### T2 — P1：TimeCourse 显式请求的配对列缺失时，实际模型静默变成非配对

- 位置：`templates/TimeCourse/run_analysis.R:285-287,297-304`；`RNAseq_lib/timecourse_utils.R:239-253`。
- 触发：配置 `SUBJECT_COL="patient_id"`，count metadata列名实际为 `patient` 或缺失该字段。两处都用“非空且字段存在才处理”，没有对显式请求缺失的字段报错。
- 确定影响：重复测量被当作独立样本拟合，误差结构及显著性可变；配置快照仍带请求的 SUBJECT_COL，容易误读为已经做了配对。
- 实际复现：500 genes×12 samples，6 patients×2 times；同样数据 `subject_col="patient_id"` 真正完成 DESeq2 拟合，最终 design为 `~time`；`subject_col="patient"` 为 `~patient + time`。检查函数末尾的实际dds design，不是仅匹配源码文字。
- 复现：`reproduce_subject.R`、`reproduce_subject.log`。为了查看模型，临时进程替换了最后的结果导出函数，只读取真实拟合dds；没有替换 DESeq2 模型或仓库文件。
- 建议：任何显式传入的 subject/condition/design变量必须存在；验证患者×time 的重复/缺失结构、设计秩、实验单位，并把最终 design和保留样本写入结果。配对+其他协变量的完整可估计公式应由契约传入，不能依靠模糊自动推断。

### T3 — P1：TCGA 生存端点与患者单位处理不够可靠

- 位置：`RNAseq_lib/tcga_utils.R:108-128`；`templates/TCGA_GEO/run_analysis.R:217-227,301-305,326-337,358-372`。
- 当前行为：time=`pmax(days_to_death,days_to_last_follow_up)`；任何非DEAD字符串均status=0；DEAD但无death time可以拿随访时间当死亡时间；每个sample barcode逐行保留，未形成一患者一条生存记录，也未用患者聚类方差。
- 实际复现：DEAD/death100/followup200输出event at200；Unknown/followup100输出censored at100；DEAD/death缺失/followup100输出event at100；同一患者TCGA-AA-0001的01A、01B均成为独立生存记录。以上均由当前 `prepare_tcga_survival` 实际输出，详见 `reproduce.log`。
- 影响条件：存在未报告状态、冲突/不完整随访，或同患者多个RNA样本/aliquot时；会改变事件时间、病例集合、事件计数、KM和Cox的权重/方差，结果不可作为自动可靠的预后结论。若真实输入已由外部彻底清洗并保证一患者一主肿瘤，此项可能不触发。
- 建议：严格映射ALIVE/DEAD并区分未知；按事件状态选择合法endpoint，冲突与无可确认死亡日期的记录需明确策略；采用病例/患者级主样本选择规则并保留排除清单；对GDC新版follow_up字段做显式版本契约。不要仅用样本barcode无条件跑生存。
- 当前官方依据：[GDC API v8.5.0（2026-06-29）更新](https://docs.gdc.cancer.gov/API/Release_Notes/API_Release_Notes/#v850)新增follow_ups.days_to_follow_up，并明确只纳入已知alive/dead状态。项目不是调用该API的生存结果，因此不能把API修复视为本地代码自动修复。

### T4 — P1/P2：专题 TME 图传入 BH 参数却显示原始 P 值

- 位置：`RNAseq_lib/tme_utils.R:590-599`、`810-818`、`840-847`；专题TME runner调用这些helper，例如 `templates/TME/run_analysis.R:337-341,439-442`。General是否受影响应按实际采用的另一个绘图入口判断，不泛化。
- 原因：`ggpubr::stat_compare_means(comparisons=...)`转入逐对比较分支，不使用这里传入的 `p.adjust.method="BH"`。ggpubr1.0.0实际还会主动打印该分支为unadjusted的提示。
- 实际复现：3 groups×15 samples，单celltype；图A-C标0.0072，真实 rawP=0.007165436，BH=0.02149631；B-C图0.16，raw=.159761976，BH=.23964296。不是字体或四舍五入问题。
- 复现：`reproduce.R`/`reproduce.log`/`tme_bh.pdf`，通过 `ggplot_build`读取最终标注层。
- 进一步口径问题：单celltype图 `plot_tme_per_celltype_pdf`在每个celltype内调用 `pairwise_effect_table(...BH)`，并非跨所有celltypes的BH。两组实验时，每celltype只有一个P，实际上没有跨细胞型的多重检验保护。只要事先声明目标检验家族，这可以作为探索性汇报；当前模板没有清楚记录家族，而且组合图与单图之间还可能不一致。
- 建议：先生成并保存唯一统计表（含comparison/celltype/n/effect/rawP/adjustedP/检验家族），所有图从它取值；增加多组且跨多细胞型的数值验收。为真实配对/协变量分析提供对应模型；当前专题TME只有默认非配对t-test配置路径。

### T5 — P2：TimeCourse summary 忽略用户修改后的 DEG 阈值

- 位置：`RNAseq_lib/timecourse_utils.R:288-305`；`templates/TimeCourse/run_analysis.R:308-328`。
- 原因：writer调用 `summarize_timepoint_deg`时没有传入cutoff且自身没有cutoff参数，因此始终用padj=.05、LFC=.5；runner火山图传了配置值。
- 实际复现：两基因(padj=.03,LFC=.8)与(.001,2)，配置期望.01/1时应仅1个；summary输出2个。全基因DESeq2统计本身未变，但summary CSV、条形图与火山图及研究者设定不一致。
- 建议：显式阈值统一对象，传到summary/DEG集合/图；输出带阈值列，多阈值时产生每层summary。专题模板目前尚未达到General的完整阈值驱动能力。

### T6 — P2：GDC 默认下载分支的 gene_type 注释列会导致失败

- 位置：`templates/TCGA_GEO/run_analysis.R:166-174`；`RNAseq_lib/tcga_utils.R:33-45,54-64`。
- 原因：`build_id_map_from_se`默认保留gene_type；runner调用 `symbolize_and_dedup`时不提供 `biotype_col`，默认NULL。后者从join后所有列减去id/symbol/biotype来猜expression列，因而把字符gene_type纳入rowMeans。
- 实际复现：3genes×2samples加典型gene_id/gene_name/gene_type映射，报 `"'x' must be numeric or complex"`。
- 影响：典型GDC下载路径中断；不会静默生成错误主结果，但说明“TCGA下载到分析已全面验证”的说法不成立。若用户自制只有两列的map则不触发。
- 建议：在join前保存原始sample列集合，仅这些列参与表达计算；加由SummarizedExperiment直接贯通build-map→symbolize的测试。目前两个helper分别测试所以接口不匹配未被发现。

### T7 — P2：WGCNA 声明支持 signed hybrid，但把它原样传给 TOMType

- 位置：`templates/WGCNA/config.R:38,70-72`；`templates/WGCNA/run_analysis.R:176-181`。
- 实际复现：30samples×100genes，`networkType="signed hybrid",TOMType="signed hybrid"`，WGCNA1.74报Invalid TOMType；支持值包含signed/unsigned，但没有signed hybrid。
- 影响：显式允许的配置无法运行，不影响默认signed网络已保存的结果。
- 建议：NETWORK_TYPE与TOM_TYPE分别声明并验证合法组合，不能把名称当作相同枚举；对所有允许的配置分支做最小模型构建检查。

### T8 — P1：内置28组免疫签名与所引 Charoentong2017 原始S6逐项不符

- 位置：`RNAseq_lib/tme_utils.R:3-35`，默认由 `run_tme_ssgsea`（202行）及专题TME/General中所用签名分支消费。
- 一手来源已取得：原论文 DOI `10.1016/j.celrep.2016.12.019` 对应 PII `S2211124716317090`；出版商[原始补充表 S6](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716317090-mmc3.xlsx)，Sheet1表头为 `Table S6. List of Pancancer immune metagenes.`。本地 `charoentong_mmc3.xlsx`，MD5 `8d2a95c9893f3fb96bfa1c39384dbee9`。另已取得出版商[补充方法](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716317090-mmc1.pdf)，说明其参考从表达/相关筛选获得782 immune genes，并指向S6；不是任取同细胞类型常见marker。
- 实际逐项核验：只规范原表尾空格、双空格、`memeory`拼写与两种NK celltype标签，没有对gene做任何删减。**28组精确匹配为0/28**；原表782条gene entries且782个独立gene，内置表331条且193个独立gene。Activated B原26/模板19/shared9；Activated CD8两边都26但shared10；Macrophage原33/模板15/shared0。并非只有集合大小不同，也不是纯粹原表的简化子集；各组均有原表中未列入此组的新gene。
- 影响：当前实际跑的ssGSEA程序确实是ssGSEA，但默认gene sets不是文档/源码声称的原论文参考。分数、组间差异和细胞型解释会改变；没有证据证明这些替代marker集合具有与原表相同的特异性或验证性能。改变背景gene数/测序过滤也不能解释当前静态常量列表已被替换的事实。不能据此断言替代集合在每个数据集都毫无生物价值，但必须撤销“原始Charoentong签名已实现并被验证”的含义。
- 复现：`verify_original_signatures.R`、`verify_original_signatures.log`；`signature_original_vs_template.csv`包含每组原数/现数/交集数/添加删除gene供逐项核查。
- 建议：默认加载有来源/版本/checksum的原始签名资源，建立常量与原表逐项一致性回归测试；若保留目前marker panel，必须改名为自定义/改编集合并逐项记录理由，单独验证，不能借用原方法引用来继承其准确性。重新计算受此默认ssGSEA分支影响的结果，主DESeq2/其他去卷积算法无需因此全部重跑。

## 科学适用范围与成熟度评价

### TME

科学上合理的现状：原始count、TPM、log2(TPM+1)和VST入口做了区分；默认RNA-seq不做CIBERSORT quantile normalization；native mouse reference与human-ortholog支路分开；已记录映射和参考覆盖；确实调用ssGSEA并明确其为enrichment score（但默认签名的科学来源存在T8实质缺陷）；native-vs-IOBR比较要求物种/参考/scale匹配，不能把一致性当成生物学真值。

不足：专题TME统计仍以无协变量、非配对组间t-test为主；去卷积相对比例的成分约束、参考不匹配、疾病/处理引起marker表达变化、跨物种映射损失，不能只靠多算法同时输出消除。没有外部真实比例/病理/流式的验证接口与结果校准标准。缺失部分IOBR方法时helper只是warning，至少一个方法成功就继续，runner最后仅阻止“全部方法都无结果”；General已有更强requested-job保障，专题尚未同步。native CIBERSORT perm>0还没有显式seed/config契约，独立run的P值不会自然保证一致（未在本次运行昂贵置换）。

先进性：现有CIBERSORT/EPIC/xCell/ESTIMATE/ssGSEA属于成熟常用工具，年份旧不等于无效。但算法数量不代表先进性；缺少以匹配组织/物种/任务参考做选择和benchmark的可配置路径。[xCell2原论文（2025）](https://pmc.ncbi.nlm.nih.gov/articles/PMC12492622/)已提供可训练的人/鼠参考和独立验证示例，适合作为以后有需求时评估的候选，而非要求无条件替换所有现有方法。本文未独立复核该论文优越性声明。

### WGCNA

科学上合理：输入规范化矩阵而非raw count，按MAD筛选而非先挑DEG；模块eigengene颜色映射及kME已修复；trait缺失值使用每个模块×trait的实际有效n；排除grey hub；保存net/datExpr/traits供复查。README已经提示作者的15/20独立样本建议，不能把这个说成“完全没提醒”。

不足：模型仍为Pearson网络和简单模块-trait相关，未提供显式covariate-adjusted module-trait模型、全矩阵FDR、网络稳定性/重采样/独立队列module preservation、hub选择阈值和与trait关联的联合证据。rawP有明确文件名，rawP输出本身不算计算错误；问题是自动热图容易被当成经全面校正的发现依据。自动power失败后取最高scale-free R²也只是fallback，不是通过科学质量门槛。[作者FAQ](https://edo98811.github.io/WGCNA_official_documentation/faq.html)建议检查强分组/批次驱动、慎用DEG筛选、考虑robust bicor及maxPOutliers，并不支持只凭某个R²最大值保证网络有效。

能力定位：能生成探索性共表达网络；无法凭现有hub CSV证明调控因果或可复制生物marker。“样本大+校正合理+验证”比新增网络画法更值得优先开发。

### TimeCourse

科学上合理：Mfuzz用规范化表达、先按time聚合、固定seed、显式核心membership；DEG在raw count上统一拟合、可加入subject；对interaction显式报错，不会把交互模型main effect伪装成整体动态结论。物种OrgDb选择已修复。

局限：只是按时间平均的Mfuzz描述性轨迹+加性time-vs-baseline Wald比较；多condition输入也只按time聚合，会把相反治疗反应平均掉。配置没有condition×time、非线性/spline整体检验、动态差异分类、受试者随机效应等。现有README已明确不支持interaction，这是能力边界，不是尚未发现的代码bug。真实纵向研究不能机械认为“跑了TimeCourse模板就检验了处理改变动态轨迹”。独立输入的normalized expr与raw count还应核对来自同一数据/样本选择；样本顺序校验不足以证明二者预处理来源一致。

### TCGA/GEO与生存

科学上合理：对raw integer count做DESeq2，normalized GEO不应直接进此分支；有TPM时用于展示、否则VST而非log2(raw count+1)；普通KM+连续表达Cox工具存在。

局限：runner设计硬编码 `~condition`，不提供年龄/性别/批次/患者配对/肿瘤亚型等可估计协变量设计；过滤要求75%全体样本表达，会丢弃在少数组（通常normal）特异表达的基因，具有明确功效/覆盖偏向。survival runner只把 `GENES_FOR_SURVIVAL`加入 `surv_df`及Cox vars，所谓multivariate实际上只是在多个基因间调整，未把临床混杂变量加入；helper虽可接受多变量，不等于模板已完成临床调整。没有PH诊断、事件量/参数量适用性检查、非线性、分层、验证集、缺失机制或多重生存筛查口径。median/quartile两个分组一起出图不能自动支持“独立预后因子”。

GEO只取GSE第一个ExpressionSet且缺少明确platform选择、元数据字段映射/归一化尺度来源；当前实际runner后面又要求TCGA样本barcode分组，因此它不是通用GEO分析完整适配器。正常normalized SeriesMatrix会被拒绝属于正确保护，但“支持GEO”的覆盖面应明确限制或给独立路由。当前TCGA_GEO也没有看到MAF/CNV/methylation/GTEx整合分析模块（不能因为模板名字或skill描述而算作已有功能）。

## 现有测试证明了什么、没有证明什么

- 本次专题没有跑全套；根任务负责全套。专题在R4.6.1、ggpubr1.0.0、WGCNA1.74环境完成以上最小复现；日志带sessionInfo。
- `test-tme-routing.R:28-38`数值检查TPM完整feature universe，但显式给Length，所以不覆盖默认坐标语义错误。
- `test-tme-routing.R:40-51`确实对照GSVA ssGSEA返回值；这是有用算法一致性检查。
- `test-tme-routing.R:54-93`验证native human/mouse scale不变性、分数和为1、单样本等；使用perm=0，无法证明置换P值重现性。测试用reference自身线性组合也不足以证明真实复杂组织准确度。
- `test-wgcna-correctness.R`复算kME/实际n等，价值明确；不覆盖signed-hybrid TOM枚举、模块稳定性或独立队列复现。
- `test-timecourse_utils.R`覆盖默认阈值helper及拒绝interaction，没有测试修改配置阈值后的writer/图一致性和缺失SUBJECT_COL实际模型。
- `test-tcga_utils.R`分别检验build_id_map和symbolize，缺少把带gene_type的默认输出接到下游；文件开头明确不测GDC下载。`test-survival_utils.R`检验合法连续协变量HR和CI形状，没有检验TCGA端点清理、重复患者、PH违反等。
- `examples/demo_RNAseq_TME/run_demo.R:61-74`明确RUN_IOBR=FALSE、RUN_CIBERSORT=FALSE：六demo全过不等于所有TME算法和统计分支都经过生产验收。
- `examples/demo_RNAseq_TCGA_GEO/run_demo.R:47-48`关闭GDC/GEO下载：示例是local-file mode，不能证明下载适配器可运行。
- `examples/demo_RNAseq_TimeCourse/run_demo.R`使用默认阈值，不能发现T5；WGCNA示例有部分数值断言但默认网络类型。

## 本次边界

未下载GDC/GEO整队列，未重算真实旧项目，未运行完整外部IOBR/ESTIMATE/大量CIBERSORT置换，未对最新xCell2等新方法实测性能，未完成所有notebook与CLI的逐句等价性检验。所述默认路径/科学边界基于已读当前runner、helper、config、测试和部分文档；未审阅的入口不被自动判定安全或有错。

建议优先级：先修复T1、T2、T3、T4、T8这类数值/实验单位/统计口径/科学参考风险，再补T5–T7与真实边界case集成测试；再按研究需求扩展临床模型、纵向模型、网络/去卷积验证。功能扩张应跟随科学问题，不要求把所有生信分析塞进矩阵下游模板。
