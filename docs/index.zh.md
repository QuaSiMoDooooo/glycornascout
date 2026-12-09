# GlycoRNAScout

GlycoRNAScout 提供统一的 Python API 与命令行接口，用于运行 12 套经过验证的 RNA
鉴定流程和 3 个下游分析工具。

## 一个引擎，三种接口

| 接口 | 入口 | 适用场景 |
| --- | --- | --- |
| 命令行 | `glycornascout` | 交互分析、定时任务与批处理 |
| Python API | `GlycoRNAScout` | Notebook 和应用集成 |
| 原生运行时 | 统一 Web 注册表 | 科学执行与溯源记录 |

package 负责校验输入结构、实验设计、参考模式与工具参数，再调用 Web 注册表选定的原生模板和参考数据合同。

## 支持的分析路线

- **位点级：** GlycoRNA RT-stop mapping 返回 RT-stop 位点、RNA 身份和支持计数。
- **RNA 级：** 11 套流程，覆盖 glycoRNA、细胞表面 RNA 和 ER-RNA。
- **工具：** BLAST 核酸检索、RNA 二级结构比较和位点级 motif 分析。

## 首次检查

```bash
glycornascout doctor
glycornascout catalog --route rna
glycornascout catalog --route site
```

继续阅读[安装](installation.md)和[快速开始](quickstart.md)。
