# 架构

## 核心边界

```text
YAML config / Python API / CLI
             |
       package validation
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
| `catalog` | 冻结的 12 套流程元数据和文献背景 |
| `config` | Pydantic 分析、样本和参考结构 |
| `runtime` | 原生路径发现、激活和 doctor 检查 |
| `autobuild` | 物种解析、来源计划和下载 |
| `ensembl_autobuild` | 官方 Ensembl 解析和非核心来源编译 |
| `engine` | Web/原生设计绑定与完整 FASTQ 执行 |
| `results` | candidate 查询和 FASTA 选择 |
| `tools` | BLAST、二级结构和 motif 适配器 |
| `api` | 稳定 Python API |
| `cli` | Typer 命令界面 |

## 唯一事实来源

原生算法、参考角色和样本角色合同保留在已验收 GlycoRNA 运行时中。package 不另建计数单位、统计检验或参考身份。

## 依赖倒置

- `WebserverEngine` 依赖运行时路径和显式注册表状态。
- 工具适配器依赖公开结果文件和原生可调用接口。
- 网络访问隔离在 auto-build 计划和下载中。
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
- 参考 ZIP 是否存在；
- 输出目录保护。

完整参考清单、来源 checksum、count matrix 和科学验收仍由原生校验负责。
