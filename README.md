# 文献签名数据集：输入表达矩阵和分解结果

[正式报告](https://github.com/XX-114514/nmf_benchmark/tree/claude/formal-results-20261223/log/2026-12-23_formal_results) 所用数据。这是独立的数据分支，与 main 没有共同历史，**不要合并**。只取这个分支：

```
git clone --single-branch -b data/formal-results-20261223 https://github.com/XX-114514/nmf_benchmark
```

## 内容

- `inputs/<数据集>/`：各方法读的输入。`counts_genes_x_cells.mtx.gz` 是 4,000 个高变基因 × G1 期恶性细胞；Raghavan 和 van Galen 是 UMI 计数，其余 4 个是 TPM。`gojo_pf`、`gojo_st` 只有细胞名单，供分部位打分用。
- `runs/<数据集>/<方法>.tar`：分解结果，K = 2–12。解包后是 `<方法>/K<K>_s<种子>/`，其中 `W.tsv.gz` 是基因 × 程序，`H.tsv.gz` 是程序 × 细胞，`run_info.json` 是参数。
- GeneNMF 拆成 `GeneNMF.metaprograms.tar`（最终签名）和 `GeneNMF.sample_programs.<种子>.tar`（逐样本分解）。
- `SHA256SUMS`：校验值，用 `sha256sum -c SHA256SUMS` 检查。

没有包括：全基因的 h5ad、cNMF 的中间文件、`gene_sd.txt`。

## 来源

Venteicher 2017、Tirosh 2016、Filbin 2018、Raghavan 2021、van Galen 2019、Gojo 2020。矩阵和细胞注释经 3CA（Curated Cancer Cell Atlas）网站取得，之后按 CanSig 的流程做了质控和筛选。数据的权利属于原作者，使用时请引用原文并遵守其条款；这里没有另外授予许可。
