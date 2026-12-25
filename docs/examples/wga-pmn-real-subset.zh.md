# WGA 公开示例结果

查看 WGA glycoRNA profiling 的两库分析结果，包括候选表、证据表和注释。
分析取 GSE224128 的 SRR27034834（pMN Input）与 SRR27034830（pMN WGA）
各自 FASTQ 的前 250,000 条记录。

| 文件 | 内容 |
| --- | --- |
| [Candidates](../assets/examples/wga-pmn-real-subset/candidates.tsv) | 39 条候选记录 |
| [Evidence](../assets/examples/wga-pmn-real-subset/evidence.tsv) | 39 条捕获文库与输入文库的配对证据 |
| [Annotations](../assets/examples/wga-pmn-real-subset/candidate-annotations.json) | 39 条候选注释记录 |

分析使用 source-only GRCm39 custom 参考、`count > 30 * N` 且 `N=2`、独立
BH FDR `< 0.05` 和 RPM fold `>= 4`。WGA 与 Input 的 mapped-read 分母分别为
94,714 与 62,442 reads。

第一条候选为 `Candidate-000001`，参考 RNA 为 `URS00027E1AA4_10090`，精确序列
为 `AAATCGGTCGTCCGACC`。其 evidence 行记录 141 条 WGA reads 与 5 条 Input
reads。

输入准备、Auto Build、分析与导出命令见
[完整 FASTQ 教程](../tutorials/wga-glycorna-profiling.zh.md)。
