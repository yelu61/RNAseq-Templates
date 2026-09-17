# 成果接口与生命周期验收 — 2026-09-17

本次完善 RNAseq-Templates、TCGA 和两个独立安装的 skill 的成果交接。
验证范围是接口、文件来源、更新/交付/归档行为；未重新运行真实研究项目的
统计分析，也不据此重新认证历史生物学结论。

## 已实施

- RNAseq：新增只读 `describe_results()`，原生导出支持自定义路径 TSV；
  保留完整阈值结果和父/派生来源，不要求 panel。
- TCGA：CLI 和 pipeline 子任务记录配置快照、输入/输出哈希及环境；
  已执行运行不可覆盖。修复 pipeline 报告目录预检：合法的此前步骤引用
  推迟到实际执行解析，未来步骤、错误字段和独立任务中的占位引用仍拒绝。
- bulk skill：两个原生格式映射到同一 RUNS/ARTIFACTS 登记；
  RNAseq 派生绑定父状态，TCGA pipeline 根任务绑定子任务来源。
- manager skill：自由成果选择、更新、一次回退、完整交付快照、校验和
  只读归档计划。手工内容保留，分享包中标明未登记来源。
- TCGA 清理：默认预览，筛选条件使用 AND，实际操作要求新鲜的保护/候选
  清单；只进行可恢复移动，不删除运行数据。

## 实际执行的验证

| 检查 | 结果 |
|---|---|
| RNAseq `test-delivery-utils.R` | 全部通过；包括 Unicode 自由路径、来源/阈值保留、碰撞拒绝与 CLI |
| skill 包验证 | 6 个包通过 |
| skill 完整 unittest | 261 项，253 通过、8 跳过、0 失败 |
| TCGA 完整 smoke suite | 全部通过：introspection 5、templates 35、dispatch 29、inference guards 12、pipeline preflight 6、Python adapter 4，另有原生来源与可恢复归档 fixtures |
| 两后端跨仓库贯通 | 通过，使用实际 R 来源记录函数及 Python/R 命令接口 |
| 已有 202608ZJF 接入检查 | 只读识别旧登记表列结构；新版接口明确拒绝静默迁移 |

跨仓库脚本为 `tests/integration/result_lifecycle_smoke.py`。它生成明确标注的
合成结果文件，依次验证：两种 R 来源记录 → 双后端适配 → 同一登记接口 →
混合成果选择 → 当前成果更新/回退 → 交付冻结 → 移除原生运行后独立校验。
同时将 manager 生成的真实归档计划传入 TCGA，验证只移动未选中的测试运行，
随后按归档记录恢复。仅在临时目录执行这些移动。

```bash
python3 tests/integration/result_lifecycle_smoke.py \
  --skills-root /path/to/agent-ready-research-skills \
  --tcga-root /path/to/TCGA
```

TCGA Python adapter 测试使用已有的含 pandas 的 Python 环境；系统 Python
缺少 pandas。没有安装新环境或软件。其余 R 检查使用现有 Rscript。

## 使用边界

当前成果是明确选择的展示副本；一次执行成功不会自动替换当前采用结果。
同名交付包不可覆盖；未知手工依赖使归档候选清单为空，需先核实依赖。
两次目录 rename 之间存在短暂窗口；异常中断保留工作副本和日志，由明确的
恢复步骤处理，不宣称跨文件系统事务或自动崩溃恢复。

202608ZJF 的 `active/superseded` 和目录级成果记录不能直接等同于新版逐文件
执行/成果记录。本次保留其原目录、历史登记与分享包；今后接入需要基于真实
文件做显式映射，未知历史信息仍保留未知，不需要为了布局重跑科学分析。

本次也没有将 TCGA 的所有统计实现替换成 RNAseq 实现。统一来源和成果接口
不代表两后端所有数值方法等价，具体模型仍需按其科学适用范围选择。
