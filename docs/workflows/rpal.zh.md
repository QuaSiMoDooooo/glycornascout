# rPAL-seq

## 来源

唾液酸糖基化 RNA 的 catch-and-release 实现细胞和细胞外材料的测序分析。*bioRxiv* (2025)。DOI：`10.1101/2025.10.04.680438`。数据集：`GSE308686`。

## 研究对象

transcript 和 family 分辨率的唾液酸糖基化 RNA，并保留独立位点分支。

## 建库策略

Catch-and-release 捕获，包含 Input、IP 和 control 文库。

## 原生分析

UMI-aware mapping 与 deconvolution、long-rRNA normalization、配对 DESeq2 contrast 和确定性 tie handling。

## 证据单位

来源 contrast 下的 RNA 或 family 富集。

## 适用条件

实验遵循 rPAL 捕获设计，并且 biosample 组可保留在同一个原生比较内。
