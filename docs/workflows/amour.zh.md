# AMOUR

## 来源

解析哺乳动物细胞表面的 RNA landscape。*Protein & Cell* (2025)。PMID：`40973153`。数据集：`GSE252429`。

## 研究对象

小鼠免疫细胞类型中的细胞表面 RNA。

## 建库策略

在 B、T、HSPC、NK 和 monocyte cohort 中执行 AMOUR surface-RNA 捕获。

## 原生分析

Clumpify、single-end Kallisto 定量、transcript TPM 和按 cohort 选择。

## 证据单位

至少一个重复中高于原生 TPM 阈值的 transcript。

## 适用条件

实验使用 AMOUR 捕获和来源 R1 分析。
