# 结果联动工具教程

## 查看结果

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-name "RNA one" \
  --blast \
  --query query.fa \
  --out results/blast-rna-one
```

## 比较结构

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS0001BC57AD_10090 \
  --secondary-structure \
  --query reference-structure.fa \
  --out results/structure-rna-one
```

## 运行位点 motif

准备：

- `sequences.fa`，包含全部位点序列；
- `sites.tsv`，包含位点 ID、label 和带方向的坐标。

然后运行：

```bash
glycornascout tool \
  --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --out results/motifs
```
