# 架构

## 核心边界

```text
YAML config / Python API / CLI
             |
       package validation
             |
  规划 -> 物化任务合同
             |
   config.json + effective.json
             |
      execute: false 停止
             |
    runtime + registry binding
             |
  native template + reference contract
             |
 Snakemake -> native cohort outputs
             |
 result conversion and annotations
             |
 CLI/API result directory + tools
```

## 模块

| 模块 | 职责 |
| --- | --- |
| `catalog` | 冻结的 12 套原生流程元数据，以及独立的 General Pipeline 公开入口 |
| `general_config` | General Pipeline RNA 级配置、读段布局和预处理合同 |
| `general_runtime` | General Pipeline 包内运行时调度与结果合同 |
| `config` | Pydantic 分析、样本和参考结构 |
| `runtime` | 原生路径发现、激活和 doctor 检查 |
| `autobuild` | 物种解析、来源计划和下载 |
| `ensembl_autobuild` | 官方 Ensembl 解析和非核心来源编译 |
| `task_plan` | 纯任务/操作规划与双文件合同物化 |
| `engine` | 规划、物化、执行三阶段与 Web/原生设计绑定 |
| `results` | candidate 查询和 FASTA 选择 |
| `tools` | BLAST、二级结构和位点／RNA motif 适配器 |
| `api` | 稳定 Python API |
| `cli` | Typer 命令界面 |

## CLI 与 Python API 边界

CLI 和 `GlycoRNAScout` 调用同一套规划与执行操作。`AnalysisResult` 返回结果文件
路径，脚本通过 `ResultRepository` 读取公开表格和产物。`RuntimePaths`、
`AutoBuildManager` 及直接工具类是 package 开发扩展点，完整说明见生成 API 参考。

## 流程身份边界

`catalog.Workflow` 是公开命名的唯一来源：`public_id` 是稳定的机器可读标识，
`display_name` 是面向用户的名称。只有运行时适配器会将它们映射为原生模板键和
实验键。冻结合同与样本角色表统一使用公开 ID。原生设计和参考包离开适配器前
投影为 `workflow_id`；结果导出对 TSV、JSON、FASTA 序列头和原生归档执行相同投影。

## 两阶段执行

`plan` 校验类型化输入、解析词法路径并计算有效参数。`render_config` 只写入
`config.json` 和 `effective.json`。这两个阶段都不发现或激活运行时，不修改
`sys.path` 或环境变量，不下载来源，不解包参考，不构建索引，也不启动子进程。

`execute` 是唯一的副作用阶段。它会重新校验自定义参考，以发现规划后的删除或替换，
然后准备参考、激活原生运行时并调度原生流程。自定义 `root` 会归档到任务目录；
自定义 `bundle`/`zip` 交给原生准备路径消费。Auto-build 和全部网络访问只在此阶段发生。

CLI 的 `identify --dry-run`、`reference --dry-run`、`export --dry-run` 和
`tool --dry-run` 使用同一边界。`reference` 默认只规划；只有
`--write-template`、`--download` 和 `--build` 会显式进入执行。

## 唯一事实来源

原生算法、参考角色和样本角色合同保留在已验收 GlycoRNA 运行时中。package 不另建计数单位、统计检验或参考身份。

## 跨仓库科学合同

两层合同保持 package 行为与 Web 基线一致：

- `src/glycornascout/resources/web-contract-snapshot.json` 是 package 侧用于发行测试的
  确定性快照；
- `contracts/web-authority/2026-12-20/beb0b43d/contract.json` 记录完整 Web 审阅基线，
  覆盖 12 套原生流程、84 个参考计划、独立的 General Pipeline 公开合同、结果字段、
  坐标与计量单位、下游工具、参数边界和有意差异。
- `contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json` 记录
  WGA glycoRNA profiling 鉴定、GlycoRNA RT-stop mapping 推断和完整 Motif 工具在
  隔离 Web 源码与安装态 wheel 上的双端执行结果。较早的
  `2026-12-13/f1a17d4e` authority 与收据保持原样，供历史比较。

权威合同同时记录固定提交中的源码哈希、当前工作树哈希和已审阅工作树补丁摘要。
因此，开发分支可以准确表达实际审阅的 Web 状态，而不会把它伪装成干净提交。wheel
继续只使用 package 快照，不读取 Web 工作树。

```bash
PYTHONPATH=src python scripts/validate-cross-runtime-receipt.py
PYTHONPATH=src python scripts/export-web-contract-snapshot.py --check
PYTHONPATH=src python scripts/check-web-authority-contract.py
```

第一条命令校验冻结的跨运行时证据及其科学摘要，第二条命令确认 package 快照可由
内置合同确定性地重新生成，第三条命令逐字段比较 package 快照与版本化 Web 权威合同。
`production_cutover=false` 始终必须成立；`production_equivalence_verified=true`
表示三个代表案例通过，不表示全部流程或生产 Web 服务已经切换。

## 依赖倒置

- `WebserverEngine` 依赖运行时路径和显式注册表状态。
- 工具适配器依赖公开结果文件和原生可调用接口。
- 网络访问隔离在执行阶段。
- 测试使用纯转换和 fixture 替代外部执行。

## 数据完整性

package 校验：

- 流程与路线一致性；
- 唯一且安全的样本身份；
- 原生条件与角色兼容性；
- paired-end 布局；
- 流程专用的最小实验设计；
- 核心物种与 custom/auto-build 物种；
- Ensembl-only 流程资格、assembly accession、release 和 taxonomy；
- custom `root` 与 `bundle`/`zip` 互斥及来源安全性；
- 原生设计无法消费的样本字段；
- 输出目录保护与规划物化的幂等性。

完整参考清单、来源 checksum、count matrix 和科学验收仍由原生校验负责。
