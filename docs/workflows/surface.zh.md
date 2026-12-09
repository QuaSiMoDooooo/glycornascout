# Surface-FISHseq

## 来源

核编码 RNA 在细胞表面的自然展示及其对细胞相互作用的影响。*Genome Biology* (2020)。数据集：`GSE150237`。

## 研究对象

与细胞表面相关的 RNA gene。

## 建库策略

膜纯化、使用 antisense probe 的 FACS，或补骨脂素交联。

## 原生分析

STAR 比对、featureCounts 和 DESeq2，使用来源定义的 EL4 与 PBMC contrast。

## 证据单位

surface-associated RNA gene 的条件级富集。

## 适用条件

实验通过膜、FACS 或补骨脂素捕获测量细胞表面 RNA，并且比较在一个兼容 cohort 内定义。
