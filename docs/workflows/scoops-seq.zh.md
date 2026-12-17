# SCOOPS-seq

## 来源

细胞表面 RNA 与 RNA-binding protein 和硫酸乙酰肝素形成三元复合物，募集免疫受体。*Molecular Cell* (2025)。数据集：`PRJEB88260`。

## 研究对象

与硫酸乙酰肝素相关的细胞表面 RNA。

## 建库策略

独立组内的 Input 和 SCOOPS 文库。来源研究使用 WT 和 EXT2-KO 组，每条件
两个匹配重复；普通提交可使用任意组名，每组可包含任意非空的 Input 和
SCOOPS 文库数量。

## 原生分析

Kallisto 定量、使用任务内全部文库估计的 median-of-ratios 归一化，以及
组内 SCOOPS 相对 Input 的富集阈值筛选。

## 证据单位

组内归一化后的 SCOOPS 相对 Input 富集，对应 transcript 候选。

## 设计要求

可提交一个或多个独立组。每个组必须至少包含一个 Input 文库和一个 SCOOPS
文库；各组和各条件的文库数量可以不同，例如 1v1、2v2、3v3、5v5 或 3v5。
通过冻结的模板角色仍可复现来源研究的四条件八文库示例。
