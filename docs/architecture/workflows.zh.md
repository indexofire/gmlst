# Novel 与无方案工作流

新等位基因如何变成可复用的自定义方案，以及无方案 `tgmlst` 引擎的结构。

## Novel allele 工作流

novel allele 处理横跨 typing 命令和 scheme 命令。

### Typing 阶段

`src/gmlst/novel/service.py` 会从 typing 结果中收集 novel allele 和 novel profile。`src/gmlst/novel/writer.py` 中的 writer 负责写出：

- 各 locus 的 `*_novel.fasta`
- `profiles_novel.txt`

### 自定义 scheme 创建阶段

`src/gmlst/commands/scheme.py` 使用这些文件在 `local` 命名空间下创建 `custom_<n>` 形式的本地 scheme。元数据由 `src/gmlst/novel/service.py` 中的辅助函数构造，并与 allele FASTA、profile 文件一起写入 `.meta.json`。

因此 novel discovery 是一个可重复闭环：

```text
typing 结果
  -> novel 提取
  -> 创建本地 custom scheme
  -> 以后继续用更多 novel 数据更新 custom scheme
```

## Scheme-free typing, tgMLST

scheme-free typing 位于 `src/gmlst/schemefree/`，与基于 provider 下载的传统 scheme 路径分离。

主入口是 `src/gmlst/schemefree/typing_engine.py` 中的 `SchemeFreeTyper`，它负责：

1. 通过 `src/gmlst/schemefree/assembly_engine.py` 对 FASTQ 做可选组装
2. 通过 `src/gmlst/core/gene_predictor.py` 做基因预测
3. 通过 `src/gmlst/schemefree/cluster_engine.py` 做聚类
4. 通过 `src/gmlst/schemefree/hasher.py` 做 allele 哈希
5. 通过 `src/gmlst/schemefree/io_handler.py` 做 scheme 导入与导出

这一路径由 `src/gmlst/commands/typing.py` 暴露，不依赖传统 MLST 和 cgMLST 所使用的 provider cache 模型。

## Novel allele 端到端循环

```bash
# 1. 用 JSON 分型，保留新序列
gmlst typing mlst -s saureus_1 --format json samples/*.fna -o results.json

# 2. 提取新等位基因与 profile
gmlst utils extract -i results.json --novel-allele --novel-profile --data-dir novel

# 3. 查看生成的文件
ls novel/
# arcC_novel.fasta  aroE_novel.fasta  profiles_novel.txt

# 4. 创建本地方案
gmlst scheme create -t mlst -s saureus_1 --data-dir novel --desc "Lab 2026"

# 5. 用新方案分型
gmlst typing mlst -s custom_1 new_sample.fna
```

分型 JSON 中的新等位基因记录会携带提取到的序列：

```json
{
  "locus": "arcC",
  "call": "~23",
  "identity": 98.7,
  "coverage": 1.0,
  "novel_sequence": "ATG..."
}
```

## 无方案分型数据流

```text
reads/组装（FASTA 或自动配对的双端 FASTQ）
  ->（可选）MEGAHIT 组装（支持 -1/-2 或 -r）
  -> Pyrodigal 基因预测（auto 模式共享训练单菌 TrainingInfo，
     多进程 ProcessPoolExecutor 并行并按输入序回放）
  -> Stage-0 精确方案哈希直通（--load-scheme 增量模式跳过已知基因聚类）
  -> 精确 DNA 哈希预去重 -> MMseqs2 聚类
     （fast 模式用 easy-linclust，sensitive 模式用 easy-cluster；缺失时回退哈希）
  -> 核心位点检出率过滤（--min-presence，样本数 >=3 默认 0.95）
  -> O(1) 逐位点 allele 哈希编号
  -> 统一 TSV（FILE / SCHEME / ST / locus_1..N）或 JSON
  -> 可选 --save-scheme JSON
```

### 可比性与可复现性说明

- **同批同序确定性**：同一批样本按相同输入顺序和相同参数重跑时，位点与等位基因编号完全确定（不同 `-j` 并行度逐字节一致）。
- **换序/换参数时的距离不变性**：打乱文件输入顺序或切换聚类/预测参数可能导致位点号与等位基因号重排，但同一批菌株的两两等位基因距离与 MST 树形拓扑保持不变。
- **跨数据集不可直接混比**：不同数据集各自独立从头（de novo）跑出的 `tgmlst` 结果**不共享位点与编号空间**，不能直接合并拼表。同项目内跨批次比较请共享并按顺序更新同一份方案 JSON：

```bash
gmlst typing tgmlst -j 16 --save-scheme tgmlst_scheme.json batch1/*.fna -o batch1.tsv
gmlst typing tgmlst -j 16 --load-scheme tgmlst_scheme.json --save-scheme tgmlst_scheme.json batch2/*.fna -o batch2.tsv
```

## 各步骤所在模块

| 步骤 | 模块 |
| --- | --- |
| 分型期间收集新等位基因 | `src/gmlst/novel/service.py` |
| 序列与 profile 写出 | `src/gmlst/novel/writer.py` |
| 自定义方案创建 | `src/gmlst/commands/scheme_custom.py` |
| 基因预测 | `src/gmlst/core/gene_predictor.py` |
| 聚类 | `src/gmlst/schemefree/cluster_engine.py` |
| 哈希 | `src/gmlst/schemefree/hasher.py` |
| tgmlst 编排 | `src/gmlst/schemefree/typing_engine.py` |
