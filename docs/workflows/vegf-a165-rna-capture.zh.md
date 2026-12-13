# VEGF-A165 RNA capture

## 来源

与硫酸乙酰肝素复合的 glycoRNA 调控 VEGF-A 信号。*Nature* (2025)。PMID：`41606331`。数据集：`GSE279647`。

## 研究对象

VEGFA165 结合 RNA。

## 建库策略

VEGF-A 免疫沉淀、noVEGF control IP 和匹配 Input。

## 原生分析

UMI deduplication、Bowtie2、确定性 tie resolution、中心化 IP-control 统计和 DESeq2 模型。

## 证据单位

相对匹配阴性和 Input 文库的中心化 VEGF-IP 富集。

## 设计要求

一个 cohort，每个比较条件至少两个文库。
