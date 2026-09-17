# 参考文档导航

## 当前使用说明

| 目的 | 文档 |
|---|---|
| 选择方法和入口 | [TEMPLATE_SELECTION.md](TEMPLATE_SELECTION.md) |
| General 分步执行、阈值、派生和导出 | [GENERAL_WORKFLOW.md](GENERAL_WORKFLOW.md) |
| 配置参数及共享函数 | [PARAMETER_REFERENCE.md](PARAMETER_REFERENCE.md)、[FUNCTION_CATALOG.md](FUNCTION_CATALOG.md) |
| 原生 run 与独立分享包 | [PROJECT_OUTPUT_LAYOUT.md](PROJECT_OUTPUT_LAYOUT.md) |
| RNAseq/TCGA 职责、当前成果更新、自由分组与归档 | [RESULTS_LIFECYCLE.md](RESULTS_LIFECYCLE.md) |
| 排查运行或输出问题 | [TROUBLESHOOTING.md](TROUBLESHOOTING.md) |
| 技术报告和项目叙述报告 | [REPORT_CONTRACT.md](REPORT_CONTRACT.md)、[NARRATIVE_REPORT.md](NARRATIVE_REPORT.md) |
| 图形和特定参考资源 | [VISUALIZATION_STYLE_GUIDE.md](VISUALIZATION_STYLE_GUIDE.md)、[CIBERSORT/README.md](CIBERSORT/README.md) |
| 旧项目是否受缺陷影响、如何安排复核 | [HISTORICAL_RESULT_REVIEW.md](HISTORICAL_RESULT_REVIEW.md) |

General 当前入口以 `GENERAL_WORKFLOW.md` 为准；各专题的实际参数以对应
`templates/<Topic>/config.R` 为准。技术 HTML、项目叙述和分享目录导航分别承担
不同职责，不能仅凭任何一种报告生成成功就认定分析已通过科学审核。

## 历史审计与验收证据

- [RESULTS_LIFECYCLE_VALIDATION_2026-09-17.md](RESULTS_LIFECYCLE_VALIDATION_2026-09-17.md)：双后端成果登记、自由布局、更新/回退/交付及归档保护验收。
- [FREEZE_AUDIT.md](FREEZE_AUDIT.md)：2026-08-31 维护基线及当时使用边界。
- [WORKFLOW_INTEGRATION_AUDIT.md](WORKFLOW_INTEGRATION_AUDIT.md)：2026-09-07 修改前的入口/交付问题，文首链接后续实现状态。
- `validation/<date>/`：对应阶段的日志、校验值和检查脚本；查看各目录 README 确定验证范围。

历史文档中的旧行为、行号和校验值保留为证据，不作为当前操作指南。更新现行指南时，
通过链接说明历史状态，避免删除缺陷证据或把旧日志改成“最新版”。未建立新的目录迁移层。
