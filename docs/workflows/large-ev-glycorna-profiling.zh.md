# Large-EV glycoRNA profiling

## 来源

分析细胞外囊泡 glycoRNA，定义其在囊泡通讯中的功能。*Nature Structural & Molecular Biology* (2026)。数据集：`GSE297960`。

## 研究对象

大细胞外囊泡中的 glycoRNA。

## 建库策略

对大型 EV 进行代谢标记和 glycoRNA 富集，并包含匹配 Input。

## 原生分析

Bowtie2、保留链方向的 feature counting 和 edgeR。

## 证据单位

enriched 与 Input 文库之间的 differential feature 或 gene abundance。

## 设计要求

一个 cohort，每个比较条件至少两个文库。
