# MERR HRP-seq

## 来源

酶介导 proximity labeling 鉴定内质网腔小 RNA。*Biochemistry* (2023)。数据集：`GSE227266`。

## 研究对象

内质网腔 RNA。

## 建库策略

HRP 介导 proximity labeling，包含阴性对照和来源 total RNA affinity 实验。

## 原生分析

HISAT2、HTSeq 和 DESeq2。小 RNA 与 total RNA 使用各自来源定义的统计阈值。

## 证据单位

gene 或 feature 分辨率的 ER proximity 富集。

## 适用条件

实验使用 HRP 介导 proximity labeling，并包含所需阴性和匹配比较。
