# WGA glycoRNA profiling

## 来源

细胞表面 RNA 调控中性粒细胞募集。*Cell* (2024)。数据集：`GSE224128`。

## 研究对象

相对匹配 Input 富集的 glycoRNA 精确序列候选。

## 建库策略

代谢标记，使用 Bio、WGA 或 BioPNG 捕获，并包含同来源 Input。

## 原生分析

精确序列折叠、ncRNA 与 genome mapping、all-mapped-read RPM、单侧右尾 Fisher 检验、比较内 BH 和代表性来源注释。

## 证据单位

一条精确 RNA 序列及其 capture/Input counts、all mapped denominator、RPM fold、p-value 和 FDR。

## 原生门槛

- 总 count 严格大于 `counts_per_library × N`；
- 每个来源 cohort 一个 Input；
- 每个选定条件一个纯化文库；
- FDR 低于配置阈值；
- RPM fold 不低于配置最小值。

## 适用条件

问题关注精确捕获 RNA 序列的富集，并且存在匹配 Input 文库。
