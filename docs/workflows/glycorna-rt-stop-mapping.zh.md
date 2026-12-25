# GlycoRNA RT-stop mapping

用 GlycoRNA RT-stop mapping 比较输入文库与富集文库的单碱基 RT-stop 信号。
请准备 FASTQ 文件并选择对应物种的参考。每个位点均记录链方向与参考坐标。

## 来源

小 RNA 带有 N-糖基修饰并展示在活细胞表面。*Cell* (2021)。数据集：`GSE136967`。

## 研究对象

与 repeat、tRNA 和 genome mapping branch 相关的单碱基 RT-stop 信号。

## 建库策略

ManNAz 代谢标记，包含 Input 和 enriched 文库。技术来源 run 仍按技术 run 处理。

## 原生分析

流程执行 cascade mapping、branch-specific RT-stop calling、source-site aggregation、genomic projection 和 direct RNA annotation。

## 证据单位

一个 source-site RT-stop 坐标，包含 branch、strand、reference position、genomic projection 和 RNA annotation 记录。

## 适用条件

- 实验支持 RT-stop 位点分辨率；
- Input 和 enriched 条件可匹配；
- 问题关注位点坐标及其 RNA 身份。
