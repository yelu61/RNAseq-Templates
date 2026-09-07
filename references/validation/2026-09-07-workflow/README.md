# General 与两个 skill 的工作流验收

日期：2026-09-07。状态：本轮实现及本地验收完成；验收时尚未提交、打标签或发布。
使用范围和调用方法见[General 工作流契约](../../GENERAL_WORKFLOW.md)；
[原始审计](../../WORKFLOW_INTEGRATION_AUDIT.md)保留修改前的事实。

## 本轮交付

| 部分 | 已完成的行为 |
|---|---|
| General 入口 | notebook 逐格和 CLI 调用同一个 14 阶段实现；保存配置、状态、模型和输入/后端校验信息 |
| 多阈值 | 每个 padj/pvalue 层生成 DEG 表、火山图、适用的热图、ORA、主题/比较图及交集；GSEA 和模型不因筛选阈值增加而重复 |
| 统计与异常 | 筛选 DEG 和全基因标记表分开；配对、比较及检验配置传递到复查/重绘；GSVA 表和图共享校正结果；ORA 区分失败、空结果、不适用与关闭 |
| 派生与分享 | 支持已保存结果的局部派生；整组替换重算阶段的交付文件，防止零结果仍保留旧图；分享包为实体文件、模块目录和相对导航 |
| bulk-rnaseq-analysis | 更新领域配置、notebook 正式执行、全阈值交付、局部重算要求，增加原生运行到通用登记格式的映射工具 |
| manage-research-project | 更新通用目录/文档模板和审计；支持所选结果布局与通用运行登记，记录交付副本和父级来源，保持技术检查与科学评价分离 |

两个 skill 已修改规范源码并同步到实际安装所指向的目录，不只修改了临时副本。
原有真实项目、历史 run、ZJF 手工分享副本和两仓库中无关的未提交改动均未迁移或清理。

## 实际运行的检查

| 检查 | 结果和证据 |
|---|---|
| 最终 R 测试全集 | 1,282 项断言通过，0 失败、0 跳过；3 条 UpSetR 调用旧 ggplot2 接口的弃用警告。[日志](unit-tests.log) |
| notebook 与 R 语法 | 10 本 notebook、20 个 R 库文件通过。[日志](notebook-syntax.log) |
| 六模板示例 | General、limma-voom、WGCNA、TME、TimeCourse、TCGA-GEO 全部通过，在临时副本执行。[日志](six-demo-smoke.log) |
| 干净内核 notebook / CLI | 1,500 基因、6 样本、3 配对主体、2 个方向比较；VST、DESeq2、GSVA、ORA、GSEA 数值一致。235 个科学输出相对路径相同；notebook 实际显示 30 张 PNG 预览。[执行日志](joint-integration.log)、[路径检查](artifact-parity.log) |
| 阈值与配对 | adjusted、nominal、zero 三层；36 个 ORA 作业均有有效状态。独立配对 t 检验复算 GSVA P 值和全表 BH 校正通过。[验证日志](integration-verify.log)、[ORA 状态](ora-job-status.csv) |
| 派生与独立分享 | zero_only 派生复用模型/GSEA，重算变更的基因集；父 run 文件 MD5 未变化，分享目录无旧层或旧 ORA/热图。基础包 239 个清单文件，组合包 83 个；搬移后链接、MD5、实体文件和脚手架 README 保留检查通过。[验证日志](integration-verify.log) |
| 两 skill 组合 | 实际管理脚手架 → 原生运行 → 映射工具 → 通用登记工具；登记 3 个真实 run、861 个唯一 artifact，重复导入不变，交付副本保留父级来源，科学评价仍为 not_assessed。[日志](skill-registration.log) |
| 已安装 skill 检查 | 4 个包结构检查通过；规范源码的全部 112 个 unittest 通过。[结构日志](skills-validation.log)、[测试日志](skills-tests.log) |
| 原生报告 | 在完成 run 的临时副本上通过 rmarkdown 渲染 draft HTML；图资源、覆盖、摘要数字、152 个 PDF 非空及检查清单格式校验通过。[渲染日志](report-render.log)、[校验表](report-validation.csv) |

异常 ORA、空 CSV/Excel、已打开的图形设备保护、RunReview 配对配置继承、
非法派生、过时输入/配置检查、外部注释路径和旧清单兼容，均在测试全集中覆盖。
配对的全链路比较使用真实 R 内核；非配对行为由单元/设计测试和 General 示例覆盖，
未再执行一组完整的非配对 notebook 对照。

## 证据边界

- 全链路验收使用生成数据和本地冻结的 GO/KEGG 集合，不使用真实项目研究结果。
  六模板示例另覆盖在线 KEGG 查询；首次受网络沙箱限制的尝试未作为通过证据，
  取得网络执行权限后的成功日志保存在这里。
- 干净内核验收需要本机 IRkernel 可创建回环连接。图预览使用已安装的 PDF 渲染工具；
  实际检查了 QC、DEG 和 GSVA 预览，但未宣称逐张完成所有图的出版级视觉审阅。
- General 的 TF/TME 在主联合夹具中关闭；独立 TME 示例通过。完整 General
  可选 TF/TME 在真实配对数据和全部外部方法组合下仍需项目级验证。
- 原生 HTML 是 draft；`scientific_review` 检查通过仅表示检查清单格式有效且允许待审项，
  不表示研究结论获批。分享包生成完整模块导航，项目生物学叙述仍需另行撰写和审核。
- 六模板 smoke 在新增 `path_base=run` 清单字段之前执行；随后新路径行为通过
  专项回归、最终 R 全集和 notebook/CLI/skill 联合验收。
- 联合数值验收后，仅进一步修正摘要标题使用 `REPORT_TITLE`，并调整 notebook 首格
  默认相对路径及文档以匹配 v2 子目录。标题由最终 R 全集新增断言覆盖，notebook
  最终语法检查通过；已执行 notebook 使用绝对路径环境变量。未为这些文字/默认路径
  修改重新拟合整组数据，也未改写此前完成 run 的检查点校验值。
- 其他五类模板保留原入口架构。ZJF 历史目录未迁移、去重或删减；环境可恢复性、
  自定义研究方法和具体结论需要各项目自己的验收。

## 可复现入口

在 RNAseq-Templates 根目录执行：

```bash
Rscript tests/testthat.R
Rscript tests/validate_notebooks.R
python3 tests/integration_general_workflow.py --project /tmp/new-rnaseq-fixture
```

第三条要求 Python `nbclient`/`nbformat`、R `IRkernel` 和所用 R 分析依赖。
目录必须为空，或仅含新管理脚手架。脚本使用生成数据和冻结参考，不接触真实项目；
它会执行 notebook、CLI、派生和交付搬移检查。

组合登记检查要求先用管理 skill 在相同空目录建立 research 脚手架，再执行上述联合测试：

```bash
python3 /path/to/agent-ready-research-skills/skills/manage-research-project/scripts/scaffold_project.py \
  /tmp/new-rnaseq-fixture --mode init --profile research --apply
# 然后执行上面的 integration_general_workflow.py
python3 tests/integration/register_runs.py \
  --project /tmp/new-rnaseq-fixture --skills-root /path/to/agent-ready-research-skills
```

在 skills 规范仓库根目录执行：

```bash
python3 scripts/validate_skills.py
python3 -m unittest discover -s tests -v
```

六模板回归使用仓库临时副本中的 `Rscript examples/run_demo_smoke_test.R`，
避免向开发目录写入示例输出。最终源码校验值见 [source-checksums.tsv](source-checksums.tsv)，
本次实际联合分析环境见 [sessionInfo.txt](sessionInfo.txt)。校验表的 revision 是基线
提交标识；验收时两个仓库均包含未提交变更，应结合 SHA256 识别当时验收源码。
后续提交前的 skill 历史复核指引补充及检查另见 [publication-checks.md](publication-checks.md)。
