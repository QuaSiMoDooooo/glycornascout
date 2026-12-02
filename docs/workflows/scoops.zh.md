# SCOOPS-seq

## 来源

细胞表面 RNA 与 RNA-binding protein 和硫酸乙酰肝素形成三元复合物，募集免疫受体。*Molecular Cell* (2025)。数据集：`PRJEB88260`。

## 研究对象

与硫酸乙酰肝素相关的细胞表面 RNA。

## 建库策略

WT 和 EXT2-KO Input/SCOOPS 文库，每个条件包含两个匹配重复。

## 原生分析

Kallisto 定量、八库 median-of-ratios 归一化、四个 SCOOPS 背景因子和 hepRNA gating。

## 证据单位

transcript 或 hepRNA candidate 的背景校正 SCOOPS 富集。

## 设计要求

一个 cohort 恰好包含 8 个文库，对应 4 个条件和每条件 2 个重复。
