# WGA 公开示例结果

这些文件来自一次真实的 WGA glycoRNA profiling 两库分析，使用 GSE224128 的
SRR27034834（pMN Input）与 SRR27034830（pMN WGA）。分析前分别保留每个公共
FASTQ 的前 250,000 条记录。

| 文件 | 内容 | SHA-256 |
| --- | --- | --- |
| [Candidates](../assets/examples/wga-pmn-real-subset/candidates.tsv) | 39 条公开 candidate | `45a92c071590badf8dd035bacf8b4f4f9d31eba7392b4c43f4086315e5087405` |
| [Evidence](../assets/examples/wga-pmn-real-subset/evidence.tsv) | 39 条匹配 capture/Input 证据 | `5f946c58fc27d0d091e7a6e81defe6e20064d67bf2262f6edc38efbd670f37c6` |
| [Annotations](../assets/examples/wga-pmn-real-subset/candidate-annotations.json) | 39 条候选注释记录 | `a856391160d73df66b8e8a5b9bb4d76cdb049a8fce805395445b780fd07d8acd` |

分析使用 source-only GRCm39 custom 参考、`count > 30 * N` 且 `N=2`、独立
BH FDR `< 0.05` 和 RPM fold `>= 4`。WGA 与 Input 的 mapped-read 分母分别为
94,714 与 62,442 reads。

第一条候选为 `Candidate-000001`，参考 RNA 为 `URS00027E1AA4_10090`，精确序列
为 `AAATCGGTCGTCCGACC`。其 evidence 行记录 141 条 WGA reads 与 5 条 Input
reads。

输入准备、Auto Build、分析与导出命令见
[完整 FASTQ 教程](../tutorials/wga-glycorna-profiling.zh.md)。
