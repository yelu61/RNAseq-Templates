# 提交前补充检查 — 2026-09-07

本次追加[历史结果复核说明](../../HISTORICAL_RESULT_REVIEW.md)，并为两个 skill
补充历史缺陷影响判断、旧 backend 能力检查和纠正结果的来源记录。未修改分析算法。

- 上次验收的 57 个 backend 分析/入口/测试源码文件逐一 SHA256 比对，无变化，
  因此保留原 R 全集、六模板及联合验收证据，未为文档修改重复计算。
- 两个实际安装 skill 的规范源码重新执行包检查：4 包通过；全部 unittest：
  **112 通过**。[结构日志](prepush-skills-validation.log)、[测试日志](prepush-skills-tests.log)。
- 两项 skill 的 `quick_validate.py` 均通过；所缺 PyYAML 仅安装于临时验证目录，
  未改全局环境。[bulk 日志](prepush-bulk-quick.log)、[manager 日志](prepush-manager-quick.log)。
- 新增 3 个历史复核/旧接口场景到 `test-prompts.json`，JSON 和唯一 ID 检查通过。
  这些是后续行为验收场景，不计入 112 个程序测试，也未宣称独立 agent 实测。
- 检查 Markdown 本地链接、两仓库 `git diff --check`、新增文件范围及发布内容；
  当前 skills 变更的最终字节标识见 [prepush-skills-checksums.json](prepush-skills-checksums.json)。
  源码和文档的 whitespace 检查通过；原始日志/sessionInfo 的行尾空格保留原字节，
  未为消除日志格式提示而改写验收输出。
- 用户授权提交并推送两仓库全部修改。既有 layout-v2/backend-lock 相关修改一起
  提交；维护目录的 ` 2` 历史验证副本保留，不替换原验收证据。未加入真实研究数据，
  未迁移真实项目，未建立 release 或 tag。

历史验收日志中记录的“dirty”及当时提交号保留原样；后续 Git 提交不回写旧 run 或旧日志。
