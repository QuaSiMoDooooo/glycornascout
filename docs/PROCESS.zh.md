# 过程记录

本日志记录独立发行包完成发布准备工作时的事实。每条记录列出实际观察到的
源码状态、验证范围和剩余边界。

## 2026-12-21T00:28:59+08:00

- 包工作树为 `tmp/glycornascout-web-sync-stage2-20261217`，分支为
  `codex/glycornascout-web-sync-stage2-20261217`，基线提交为 `64e3e31`。
- 只读 Web 参考为提交 `beb0b43d`，其已审阅工作树补丁和源码哈希记录在
  `contracts/web-authority/2026-12-20/beb0b43d/contract.json`。此前的
  `2026-12-13/f1a17d4e` authority 与收据保持不变。
- authority 工作增加独立的 General Pipeline 公开合同、为 `em_tolerance`
  补充共享 `exclusive_max` 参数边界，并在导出和验证命令中显式传递收据与
  authority 路径。12 套原生模板适配器合同和 84 个核心参考计划保持独立层。
- 已保存的 WGA glycoRNA profiling、GlycoRNA RT-stop mapping 与 Motif
  跨运行时收据继续作为代表性等价证据。它们分别从封存的原生计数、原生位点
  计数矩阵和完整的 Motif 工具执行开始，并不等同于完整 FASTQ 重跑。
- 最终安装态 wheel 验证覆盖 General Pipeline 富集、双端丰度和显式
  `rpal-compatible` 预设，实际调用 Cutadapt 与 `cutadapt-em-v2`。人类
  GlycoRNA RT-stop mapping 使用包内适配器和 prepared Repeat/tRNA 资源，
  通过小型精确探针核对。固定输入 General 重放复现了保存的 22 候选与
  29 候选集合、19 个交集，以及 30 次未收敛与收敛版本的 EM 对照。
- 本地构建从 wheel 与 sdist 中排除 `.orig`、`.part`、`.tmp`、
  `__pycache__` 和字节码产物。全部门禁结果与产物身份记录在
  `audit-receipts/web-sync-stage-acceptance.md`。
- 剩余边界：未重跑完整 FASTQ cohort，未重建完整参考库，也不声明正式
  Web 已切换。本轮只修改独立包工作树；未修改 Web 代码、参考资产、
  MongoDB、生产结果或发布记录，也未执行 push、发布标签或 PyPI 上传。
