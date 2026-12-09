# rPAL-seq

## 来源

唾液酸糖基化 RNA 的 catch-and-release 实现细胞和细胞外材料的测序分析。*bioRxiv* (2025)。DOI：`10.1101/2025.10.04.680438`。数据集：`GSE308686`。

## 研究对象

分析转录本与 RNA 家族层面的唾液酸糖基化 RNA。GlycoRNAScout 将 rPAL-seq 归入 RNA 级入口。原生输出保留内部 RT-stop 分支；公开的位点级鉴定入口为 GlycoRNA RT-stop mapping。

## 建库策略

Catch-and-release 捕获，包含 Input、IP 和 control 文库。

## 原生分析

UMI-aware mapping 与 deconvolution、long-rRNA normalization、配对 DESeq2 contrast 和确定性 tie handling。

各组独立分析。RNA 比较使用 Input、IP 和 Control 齐全的重复集合；配对模型无法拟合时，结果保留归一化后的描述性效应量，不填写显著性数值。

## 证据单位

来源 contrast 下的 RNA 或 family 富集。

## 适用条件

实验遵循 rPAL 捕获设计，且每组提供自己的匹配 Input、IP 和 Control 文库。
