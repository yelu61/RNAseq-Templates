**2026-09-17 科学审计证据**

结论与优先级见 [总报告](../../SCIENTIFIC_AUDIT_2026-09-17.md)。这些材料记录审计时的当前缺陷及正向核验；没有修复分析源码，没有读取/调用 skill，也没有重算真实项目。原始源码基线与本轮环境/测试摘要见 `audit_metadata.json`。

| 文件/目录 | 内容 |
|---|---|
| `testthat.log` | 本轮完整已有单元测试输出：1283 PASS，0 FAIL，3 WARN |
| `notebook-validation.log` | 10 notebooks、20 R library 文件的结构/语法验证 |
| `integration.log`、`integration-verification.log` | 当前 General CLI、全新 IRkernel、衍生和可移动交付验证 |
| `integration-*.csv` | 集成 fixture 的阶段/任务、模型来源和运行时记录；路径属于临时合成项目 |
| `deg/` | 输入/DE/设计专项报告，实际 voom、阈值、空集合、交互和最小效应等脚本及日志 |
| `pathways/` | 通路/报告专项报告，配对置换、ORA 来源、缺失状态、复核完整性及 ORA/GSEA 正向复算 |
| `topics/` | TME/WGCNA/TimeCourse/TCGA 专项报告与函数、实际 DESeq2 拟合、TPM 反例；TME 图像为统计标注测试，不是生物学去卷积真值 |
| `engine/` | 调度/缓存隔离测试，替换生物计算和报告体；验证真实状态机，不是完整错误 HTML 重建；另保留所查看的合成火山图 |

审计临时根目录为 `/tmp/rnaseq-audit-20260917-*`。专项脚本保留审计时原始绝对路径；会在临时目录生成合成数据，不应用于真实项目目录。详见各脚本开头。重跑需要现有兼容 R 包；本轮没有安装软件。

从仓库根目录重跑已有检查：

```sh
Rscript tests/testthat.R
Rscript tests/validate_notebooks.R
/Library/Frameworks/Python.framework/Versions/3.11/bin/python3 tests/integration_general_workflow.py --project /tmp/rnaseq-science-recheck-new
```

集成目录必须全新，notebook 内核需要本机回环端口。第一次受限尝试不是软件数值错误；随后新目录实际通过。本轮没有重跑六个完整 demo、全部可选网络路径、历史真实项目或第二环境恢复。

正向检查与缺陷反例分别保留：测试通过不等于缺陷反例不存在；反例失败/错误结果也不应被写成生产代码已修复。`pathways/findings.md` 特别记录已撤销的 GSEA quality.csv 初步怀疑——当前完整报告代码已正确排除该文件，不能再列为当前缺陷。
