# Notebook 入口与配对源码

- `RNAseq_General.ipynb`：常规分析的正式交互入口，逐 cell 调用共享 General 阶段。
- `RNAseq_General_RunReview.ipynb`：可选的已有 run 复查工具，兼容旧结果；不重拟合
  DEG 模型，新增图表写到单独位置。新 General 的支持范围内修改优先使用派生接口。
- `RNAseq_General_RunReview.R`：上一本 notebook 的 **Jupytext `R:percent` 配对文本**，
  便于 Git diff、代码审查和自动测试。它与 `.ipynb` 表达同一份代码，不是另一套 runner。
  因此两者保留在同一目录，不单独移到 `templates/`。使用者通常只需打开 `.ipynb`。
- 其他专题 notebook 保留各自接口；不能由 General 的入口一致性验收推断其与 CLI 完全等价。

修改 RunReview 时只编辑一个表示，然后同步另一份：

```bash
jupytext --sync notebooks/RNAseq_General_RunReview.R
# 若编辑的是 notebook，则将上述文件名改为 .ipynb。
```

提交前运行 `tests/testthat/test-run-review-notebook.R` 中的检查：配对源码的 R 表达式
应一致，复查工具应继承原 run 的统计设置，并保持原始结果不变。历史验收的文件路径
和 checksum 不随当前文件组织调整而回写。

新项目的源 notebook 放在 `workflows/bulk-rnaseq/notebooks/`，配置放在相邻
`config/`，输出使用显式的 `analysis/runs/<run_id>/`。完整说明见
[General 工作流](../references/GENERAL_WORKFLOW.md)。
