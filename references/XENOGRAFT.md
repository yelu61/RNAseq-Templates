# CDX / PDX 人鼠双物种分析

**分析单位是一只独立动物的一份标本。** 同一文库产生两份物种特异读段，经独立计数、
过滤、归一化和建模后，按标本与预先定义的生物学关系比较结果。6 只动物贡献 6 对观察。
不会把两张矩阵按基因名拼接，也不会把动物数扩大到 12。

这是 General 的可选后续步骤。入口为分析 skill 的 `scripts/run_xenograft.py`，
计算由 [配对入口](../templates/General/xenograft.R) 和
[联合分析函数](../RNAseq_lib/xenograft_utils.R) 实现。普通 General 的 14 个阶段保持独立。
只有针对匹配的两侧结果，才会额外生成联合交付目录。

## 输入与适用范围

| 手上的数据 | 可执行的路径 |
|---|---|
| 人源肿瘤移植小鼠的双端 FASTQ | 上游 skill 按 mouse host、human graft 创建 Xengsort 索引，拆分一次。分别运行 HISAT2 和 featureCounts，生成两份 v1 交接包和一份配对回执 |
| 已确认分种的两份未归一化整数矩阵 | 两份独立的 General 输入。写清公司、分类方法、参考版本和报告位置。缺失分种表时跳过物种占比 |
| 只比对到人参考的一张表 | 可以带着鼠源错配的限制做单侧探索。要恢复宿主分析，需取回混合 FASTQ 或已分种的计数 |
| TPM、FPKM、VST 或来源不明的表 | 先确认尺度与来源。这些输入不能直接进入这个 DESeq2 执行入口 |

普通 CDX 或 PDX 中，两个物种大致对应移植物和宿主。人源化免疫系统、共同移植的人源
基质细胞会改变解释。一个物种内部的细胞来源仍无法靠物种拆分判定。
每鼠多块肿瘤、纵向重复取材、同一供体来源的多只 PDX 或笼位分配需要额外设计审核。
本入口限定横截面、每只动物一份标本。它拒绝重复的 `animal_id`。
PDX 的供体层面结论还需要独立供体支持。

## 从拆分到两份 General

准备一份共用样本表。下例仅表示字段格式，实际拟合需有足够独立重复。

```tsv
sample	animal_id	condition	batch
C01	001	Control	B1
T01	002	Treatment	B1
```

- `sample` 必须精确匹配 FASTQ 前缀和两个矩阵的列名，`animal_id` 保留前导零。
  两侧按 ID 重排，禁止取交集后静默漏样。两侧的生物学元数据、实际设计矩阵、
  contrast 权重和分子分母都必须相同。不要为了匹配两个物种给 General 加 `pair_id`。
- 完整 FASTQ 路径下，两侧使用 `MODEL_MODE=cross_species_component`，
  `HANDOFF_EXPERIMENTAL_UNIT=sample`。分别配置人、鼠参考和链方向证据。
  排除 both、ambiguous、neither 三类不确定的读段，原样保留五类统计。
- 低物种深度、组间物种构成偏移、明显的 QC 异常需要复核。即使一侧不可分析，
  仍可保留另一侧的有效结果。禁止将缺失侧补零或未经审核缩小联合样本集。

以下命令中 `P` 是项目根目录，`US` 和 `DS` 分别是两个独立 skill 的根目录。
`SPLIT` 是含 `run_manifest.tsv`、`species_split/` 和 `qc/` 的拆分输出目录。
上游的具体配置见 `$US/references/xenograft.md`。脚本锁和证据绑定见
[General 锁定执行](PRODUCTION_GENERAL.md)。

```bash
python3.11 "$DS/scripts/backend_router.py" route --source fastq --analyses xenograft,gsea --json
python3.11 "$US/scripts/pair_xenograft.py" --split "$SPLIT" \
  --human "$P/upstream/human/handoff/manifest.json" \
  --mouse "$P/upstream/mouse/handoff/manifest.json" --output "$P/upstream/pair.json"
```

配对回执 `bulk-xenograft-pair/v1` 会核对角色、两个基因组与分种索引的 FASTA 指纹、
每份已拆分双端 FASTQ 的 SHA-256、样本关系和五类读段合计。创建回执前保留原分种文件。
普通脚本生成的配对回执只绑定交接关系。要记录两侧上游脚本版本，还要分别提供
`upstream_lock` 与 `upstream_receipt`。

选择包含新模块的同一个 General 运行副本，重新冻结并针对该版本审核。
在 `$P/workflows/bulk-rnaseq/` 下各写一份配置、BulkAnalysisSpec 和 execute 模式
readiness，分别指定 human 和 mouse，`experimental_unit=sample`，采用探索性声明。
允许两侧低表达过滤结果不同。比较名称、方向、设计和协变量口径保持一致。
若使用通路比较，两侧都启用同一有方向的 GSEA 排序指标和各自物种的冻结基因集。
例如，均选用 Wald `stat`，分别使用相应物种的 GO BP 基因集。

复制 `$DS/assets/xenograft-plan.json` 为项目内的 `xenograft.json`，按实际文件修改。
路径相对该 JSON。公司已分种时删除 `pair`，填写 `external_split_source`，
没有原始分种统计时同时删除 `assignment`。从以下三项中至少选一项，删除未请求的配置。
每项给出 `file` 和 `source`，记录真实来源及版本。版本标签不会替代人工审核。

| 配置项 | UTF-8 TSV 表头，列之间用制表符 | 解释 |
|---|---|---|
| orthologs | human_id, mouse_id | 物种各自的稳定基因 ID，保留与模型键一致的版本号。提供完整关系表或审定的一对一映射 |
| pathways | human_collection, human_id, mouse_collection, mouse_id | 显式指明两侧冻结集合及可比较的 term ID。按同一生物学定义审核，不能只凭名字或编号相似 |
| ligand_receptor | ligand_species, ligand_id, receptor_id, evidence | 每行指定配体物种 human 或 mouse、配体 ID、另一物种的受体 ID 和跨物种结合或功能证据。多亚基复合物需另行验证 |

```bash
W="$P/workflows/bulk-rnaseq"
python3.11 "$DS/scripts/run_xenograft.py" --project "$P" \
  --plan "$W/xenograft.json" --run-id bulk-rnaseq__joint01
python3.11 "$DS/scripts/run_xenograft.py" --verify-delivery "$P/results/bulk-rnaseq__joint01"
```

默认先分别执行两个锁定 General。若两份合规的父运行已经完成，可以使用
`--integrate-only` 和新联合 ID，只更新映射或候选清单。换样本、模型或比较时须重做相应
预检和拟合。若其中一侧中断，保留成功侧，按常规 General 流程完成缺失的一侧后再复用。
已有输出不覆盖。两份父交付目录和第三份联合目录都应保留。

## 联合结果怎样读

| 输出 | 计算和限制 |
|---|---|
| matched_samples.csv、contrast_weights.csv | 每只动物只占一行，展示两侧库深、检出基因和 QC 标记，保留实际比较权重 |
| species_composition.csv、composition_group_medians.csv | 五类各自除以全部输入 read pairs，同时报告不确定比例和人鼠读段比值的 log2，按组汇总中位数。不能解释为肿瘤纯度或细胞比例 |
| orthologs_*.csv | 用全部拟合基因的原始 log2FC 比较方向，保留各侧基因名、标准误及各自 P 值与 padj。多重映射和缺失基因保留原因，不参与一致性汇总 |
| pathways_*.csv | 对齐完整 GSEA 结果，保留两侧 NES、校正 P 值和不可用原因。只有排序指标一致才比较。未检出不能当作负向响应 |
| ligand_receptor_*.csv、paired_associations.csv | 双向候选分别记录两侧变化方向。跨全部动物的 VST 表达先取秩，按实际设计矩阵回归后计算残差相关。每对候选只计算一次，缺失特征、残差恒定或剩余自由度小于 4 时不报相关系数 |
| coverage.csv、overview.pdf、README.html | 显示可评价分母、同向或反向数量、跨同源基因或通路的描述性 Spearman 相关和图表。统计方向时不预筛显著条目 |
| audit.json、SHA256.json | 锁定父运行、输入文件与映射来源的摘要，校验产物完整性 |

人鼠效应方向一致是描述性证据。两侧 padj 来自不同的检验集合，不能用一侧显著、
另一侧不显著来证明物种差异。联合模块不合并 P 值，不检验物种与处理的交互。
配体–受体的相关系数会受到细胞构成、肿瘤负荷和取材影响，仅用于筛选验证候选。

## 离线验证

```bash
python3.11 tests/integration_xenograft.py --skills "$HOME/.agents/skills" \
  --upstream "$UPSTREAM_PIPELINES_ROOT"
```

执行前需要让 Xengsort、FastQC、MultiQC、HISAT2、samtools、featureCounts 和装有
General 依赖的 Rscript 同时可用。脚本仅生成随机参考与人工读段，使用本机人鼠注释库
为合成基因集提供可映射的显示标签。测试逐项核对模拟计数、方向、两种输入路径、
校验和及无重拟合复用。它不评估真实人鼠同源序列的误分率或治疗效应。

本次开发验证使用 6 个模拟动物 ID、每侧 1,100 个合成特征、594,645 对双端读段。
两侧共 13,200 个样本与基因计数逐项符合真值。FASTQ 路径与已拆分的外部矩阵路径
分别拟合了人、鼠模型。60 个预设响应方向全部正确，两条路径的覆盖表、同源基因表及
配对相关表逐字节一致。两条路径各有 20 对可比通路与两个方向的配体–受体示例。
篡改拆分 FASTQ、分种统计、VST 或交付文件后，相关校验均拒绝继续。
小型人工 ORA 集合的部分 q 值无法估计，相关 q 值过滤未应用。联合通路比较取自
完整 GSEA 表。此验证只检验计算链路，未用真实 CDX 或 PDX 标本评估分类性能。
