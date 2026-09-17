# 两个后端与成果管理

本约定管理表达矩阵之后的分析与成果。上游 FASTQ 处理仍由
Upstream-Pipelines 承担；不合并 RNAseq-Templates 与 TCGA 仓库。

## 职责与交接

| 组件 | 负责什么 |
|---|---|
| RNAseq-Templates | 通用表达矩阵分析、模型/阶段状态、有效成果清单和一次性导出 |
| TCGA toolkit | 公共队列获取与整理、临床/多组学任务、配置/输入/输出的运行记录 |
| bulk-rnaseq-analysis | 研究设计与输入核验、后端调度、变更影响判断、两种运行记录的适配 |
| manage-research-project | 唯一运行/成果登记、当前成果选择、可回退更新、交付快照和归档保护 |

两后端的原生目录可以不同；统一的是结果含义与登记接口，不要求统计实现
或所有任务变成一个 runner。现有 TCGA 专属任务仍由 TCGA 运行。
公共数据整理后交给 RNAseq 时，配置必须明确表达量类型、物种、基因 ID、
样本对应关系、独立实验单位及预处理历史。TPM、VST/rlog 不能进入 counts
模型；共享患者、重复取样和 GTEx/TCGA 的来源差异不因接口统一而消失。

科学计算遵循后端锁定版本。更新 skill 不会为旧后端增加新函数，也不会让
旧结果自动通过当前科学验收。新的 TCGA provenance 只能记录今后实际执行，
不能补造历史输入、环境或成功状态。

## 管理单位是成果，不强制 panel

图、表、组合图和报告都可独立登记。按研究问题、模块或比较自由组织，
一份成果可以在多个专题出现。拼版以及 Fig 编号只在写作需要时决定。
当前选择记录引用既有 `provenance/ARTIFACTS.tsv` 中的不可变 ID；
`provenance/RUNS.tsv` 仍是执行记录的唯一登记处。

`results/` 是当前选定文件的可携带副本，内部 `RESULTS_MANIFEST.json`
记录文件、来源及所选依赖的记录快照。它描述当前展示选择，不替代原始
运行登记，也不自动赋予科学结论资格。选择必须覆盖项目声明的比较和阈值；
缩小展示范围要明确说明，不能将未展示解释为没有结果。

## 操作接口

以下脚本由各自独立安装的 skill 提供。先解析安装位置；这里的占位路径
不是项目应复制的脚本。已有项目沿用规范路径，不为了新功能迁移整棵目录。

先由 bulk 的 `scripts/build_run_registration.py` 将原生记录映射为通用 JSON，
再由 manager 的 `scripts/register_run.py` 验证并登记。RNAseq 保留 schema-v2
CSV，TCGA 使用新 schema-v1 JSON/TSV；缺少新版记录的历史运行需要单独核验。
登记前后都不推断 `scientific_readiness` 已通过。

选择文件可以保存在项目既有配置位置，例如 `result-selection.json`：

```json
{
  "schema_version": "research-results-selection/v1",
  "items": [
    {
      "artifact_id": "<已登记的实际成果ID>",
      "destination": "主要比较/差异表达.pdf",
      "collection": "主要比较",
      "label": "差异表达概览"
    }
  ]
}
```

`destination` 相对于项目映射的 results 根目录；`collection`、`label` 可选。
不要求 panel，也不要求每个目录都再套 tables/figures。多后端、多运行的成果
可放在同一个选择中，但更新必须使用完整的预期选择清单。

```bash
# 预览；不修改项目
python /path/to/manage-research-project/scripts/manage_results.py /path/to/project \
  publish --selection result-selection.json

# 将明确选择应用到当前成果；保留手工文件和一次回退
python /path/to/manage-research-project/scripts/manage_results.py /path/to/project \
  publish --selection result-selection.json --apply

python /path/to/manage-research-project/scripts/manage_results.py /path/to/project verify
python /path/to/manage-research-project/scripts/manage_results.py /path/to/project rollback --apply

# 只在正式分享、投稿或结题等里程碑冻结新包；同名包不可覆盖
python /path/to/manage-research-project/scripts/manage_results.py /path/to/project \
  release --name submission-01 --apply

# 只读列出当前/回退/交付包及其祖先所保护的运行
python /path/to/manage-research-project/scripts/manage_results.py /path/to/project archive-plan
```

发布前核验来源 SHA-256、生成运行状态和路径，准备完整副本后切换。
已经生成的文件被手工修改、目标与未登记手工文件冲突、来源改变或存在
符号链接时停止更新，保留原文件供处理。无变化的重复应用不增加版本。
当前结果使用稳定目录，上一版保存在管理目录；正式交付使用独立实体文件，
接收者不需要访问原始 runs。当前选择以及归档保留并不等于科学验收通过。

归档计划不等于删除授权。TCGA 的清理入口默认只预览，实际归档需要明确
应用和保护记录，并将候选移到可恢复的归档目录；保护记录缺失或不匹配时
不归档。按年龄或数量筛选不能绕过祖先保护。常规管理不会主动运行旧项目
清理，也不自动改动已交付结果。

## 单次导出仍可独立使用

不需要项目生命周期管理时，直接调用：

```r
source(file.path(lib_dir, "delivery_utils.R"))
inventory <- describe_results(run_dir, derivative_dir = NULL)
layout <- data.frame(
  source_run_id = basename(run_dir),
  source_path = "3-Visualization/standard/DEG/Volcano_T_vs_C.pdf",
  path = "主要比较/差异表达.pdf"
)
export_results(run_dir, new_delivery_dir, layout = layout)
```

CLI 对应 `tools/export_results.R RUN_DIR NEW_DIR [DERIVATIVE_DIR] --layout layout.tsv`。
表中只需列出改位置的成果；其他文件继续使用默认位置。来源记录保留全部
阈值与阶段输出，不会因布局修改重新计算。已有非空交付目录仍拒绝覆盖；
需要持续更新时使用上述 manager 接口，避免累积临时版本目录。

## 变更范围与旧项目

样本、输入、设计或模型设置变化需要新的模型运行；阈值变化重算完整相关
下游，颜色/尺寸变化只重绘，分组展示和文件名变化只更新交付。派生结果必须
保留模型父运行，不能根据文件较旧就移除。新运行完成后成为候选；采用哪份
成果由明确选择决定，不按时间戳自动覆盖现有结论。

旧项目的登记表列名可能不同。工具应拒绝静默改写旧合同；先检查旧记录与
真实文件，只为已核实来源做显式映射，未知信息继续保留未知。结构迁移本身
不要求重跑统计分析，也不能借迁移补造历史执行证据。
