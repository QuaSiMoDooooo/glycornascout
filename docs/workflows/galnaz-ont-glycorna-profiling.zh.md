# GalNAz-ONT glycoRNA profiling

## 来源

细胞外外泌体 RNA 具有糖基修饰。*Nature Cell Biology* (2025)。数据集：`PRJNA1132718`。

## 研究对象

使用长读长测序测量的外泌体 glycoRNA。

## 建库策略

GalNAz 标记，包含 Input 和未标记阴性对照 ONT 文库。

## 原生分析

Minimap2、Salmon ONT 和 edgeR，覆盖 transcript、gene 和 label 层级。

## 证据单位

原生 transcript、gene 或 label aggregate 的差异丰度。

## 适用条件

实验使用 ONT reads 和来源 GalNAz 外泌体设计。
