[← 命令参考](index.zh.md)

# gmlst typing

用于按已知方案或 scheme-free 流程对 FASTA、FASTQ 样本进行分型。

## mlst

对样本执行经典 MLST 分型。

### 用法
```bash
gmlst typing mlst [OPTIONS] SAMPLES...
```

### 选项

| 选项 | 说明 | 默认值 |
| --- | --- | --- |
| `-s, --scheme TEXT` | 指定 MLST 方案名称，例如 `saureus_1`、`ecoli_1`。可省略：省略时按物种自动检测，或改用 `-n`。 |
| `-n, --organism TEXT` | 按物种/方案名子串解析方案（唯一命中自动选择）。 | 必填 |
| `-g, --guess` | 无人值守混合物种分型：逐样本检测物种、自动选择/下载方案，并按 `(scheme, provider)` 路由。与 `-s`/`-n` 及 novel 参数互斥。 | 关闭 |
| `-b, --backend [blastn\|kma\|minimap2\|nucmer\|strobealign\|minibwa\|bstrobealign]` | 选择比对后端。 | `blastn` |
| `--min-id FLOAT` | 最小百分比 identity。 | `95.0` |
| `--min-cov FLOAT` | 最小 allele 覆盖度，范围 0 到 1。 | `0.95` |
| `--min-depth FLOAT` | 最小 read depth，仅用于 FASTQ。 | `10.0` |
| `--min-join-overlap INTEGER` | 拼接断裂基因两侧 contig 片段所需的最小等位基因坐标重叠（bp）。 | `10` |
| `--format [tsv\|json\|pretty]` | 输出格式。 | `tsv` |
| `-o, --output PATH` | 把结果写入文件。 | 无 |
| `--cache-dir PATH` | 覆盖缓存目录。 | 无 |
| `--force-reindex` | 重建后端索引。 | 关闭 |
| `--no-header` | 不输出 TSV 表头。 | 关闭 |
| `-t, --threads INTEGER` | 后端使用的线程数。 | `1` |
| `-j, --jobs INTEGER` | 样本级并行 worker 数。 | `1` |
| `--count-same-copy` | 统计同 allele 的 multicopy 命中，目前主要用于 `blastn`，并显示 `1,1` 这类记法。 | 关闭 |
| `-q, --quiet` | 仅保留错误输出。 | 关闭 |
| `--novel-allele` | 把 novel allele 序列写入 `{locus}_novel.fasta`。 | 关闭 |
| `--novel-profile` | 把 novel ST profile 写入 `profiles_novel.txt`，需要同时启用 `--novel-allele`。 | 关闭 |
| `--data-dir, --output-dir PATH` | novel allele 和 profile 输出目录。 | 当前目录 |

### 示例
```bash
gmlst typing mlst -s saureus_1 sample.fasta
gmlst typing mlst sample.fna                    # 自动检测物种和方案
gmlst typing mlst --guess assemblies/*.fna      # 混合物种批处理
gmlst typing mlst --guess assemblies/*.fna > results.tsv   # 直接重定向，无需 -o
gmlst typing mlst sample.fna --format json > results.json
gmlst typing mlst -s saureus_1 -b minimap2 sample_R1.fastq.gz sample_R2.fastq.gz
gmlst typing mlst -s saureus_1 --format json samples/*.fasta -o results.json
```

### 注意事项
- 不指定 `-o/--output` 时，结果输出到 stdout；候选列表、交互提示、进度条、状态信息和日志都输出到 stderr，因此可以直接用 `gmlst typing mlst ... > results.tsv` 或管道保存/传递 JSON、TSV，stdout 始终只含结果数据。
- 不带 `-s`/`-n` 时，物种自动检测只使用第一个非 FASTQ（FASTA）样本解析出**一个**方案并应用于整次调用；选定方案若尚未缓存，会在分型开始时自动下载。若输入包含不同物种，未加 `--guess` 时后续样本会被按错误的方案分型。
- 检测存在歧义时会列出候选供交互选择；非交互运行会以状态码 2 退出并提示使用 `-s` / `-n`。混合物种 FASTA 请使用 `--guess`：逐样本检测物种、自动下载缺失方案、按方案/provider 分组，TSV 每个方案单独成节，无法解析的样本带原因跳过；`--guess` 与 `-s`/`-n` 及 novel 参数互斥，且因物种检测依赖组装序列会跳过 FASTQ 样本。
- `mlst` 会自动识别常见的双端 FASTQ 命名模式，例如 `_R1/_R2`、`_1/_2`、`.1/.2`，并把它们作为 paired-end 输入传给支持的后端。
- 支持 `.fastq`、`.fq` 和 `.gz` 变体。
- `JSON` 输出包含每个位点的结构化调用信息，适合后续 novel 数据提取。

---

## cgmlst

对大型 cgMLST 或 wgMLST 方案执行分型。

### 用法
```bash
gmlst typing cgmlst [OPTIONS] SAMPLES...
```

### 选项

| 选项 | 说明 | 默认值 |
| --- | --- | --- |
| `-s, --scheme TEXT` | 指定 cgMLST 或 wgMLST 方案名称，例如 `vparahaemolyticus_3`。可省略：省略时按物种自动检测，或改用 `-n`。 |
| `-n, --organism TEXT` | 按物种/方案名子串解析方案（唯一命中自动选择）。 | 必填 |
| `-g, --guess` | 无人值守混合物种分型：逐样本检测物种、自动选择/下载方案，并按 `(scheme, provider)` 路由。与 `-s`/`-n` 及 novel 参数互斥。 | 关闭 |
| `-b, --backend [blastn\|kma\|minimap2\|nucmer\|strobealign\|minibwa\|bstrobealign]` | 选择比对后端。 | `minimap2` |
| `--min-id FLOAT` | 最小百分比 identity。 | `95.0` |
| `--min-cov FLOAT` | 最小 allele 覆盖度，范围 0 到 1。 | `0.95` |
| `--min-depth FLOAT` | 最小 read depth，仅用于 FASTQ。 | `10.0` |
| `--min-join-overlap INTEGER` | 拼接断裂基因两侧 contig 片段所需的最小等位基因坐标重叠（bp）。 | `10` |
| `--format [tsv\|json\|pretty]` | 输出格式。 | `tsv` |
| `-o, --output PATH` | 把结果写入文件。 | 无 |
| `--cache-dir PATH` | 覆盖缓存目录。 | 无 |
| `--force-reindex` | 重建后端索引。 | 关闭 |
| `--no-header` | 不输出 TSV 表头。 | 关闭 |
| `-t, --threads INTEGER` | 后端使用的线程数。 | `1` |
| `-j, --jobs INTEGER` | 样本级并行 worker 数。 | `1` |
| `--count-same-copy` | 统计同 allele 的 multicopy 命中，目前主要用于 `blastn`。 | 关闭 |
| `-q, --quiet` | 仅保留错误输出。 | 关闭 |
| `--prefilter-k INTEGER` | cgMLST 组装预过滤使用的 k-mer 长度。 | `31` |
| `--prefilter-top-n INTEGER` | 预过滤阶段每个位点保留的 Top N 候选数。 | `20` |
| `--prefilter-min-loci-fraction FLOAT` | 信任预过滤结果所需的最小位点比例。 | `0.3` |
| `--no-prefilter` | 关闭 cgMLST 组装预过滤，改用完整位点索引路径。 | 关闭 |
| `--novel-allele` | 把 novel allele 序列写入 `{locus}_novel.fasta`。 | 关闭 |
| `--novel-profile` | 把 novel ST profile 写入 `profiles_novel.txt`，需要同时启用 `--novel-allele`。 | 关闭 |
| `--data-dir, --output-dir PATH` | novel allele 和 profile 输出目录。 | 当前目录 |
| `--cds-coordinates-out PATH` | 把预测到的 CDS 坐标导出为 TSV，便于和 chewBBACA 结果对照。 | 无 |
| `--call-policy [default\|chewbbaca]` | 指定输出分类策略。 | `default` |
| `--chew-cds-gate / --no-chew-cds-gate` | 在 `--call-policy chewbbaca` 下，是否要求证据先通过预测 CDS gate。 | 启用 |

### cgMLST 模式

| 模式 | 说明 | 适合场景 |
| --- | --- | --- |
| `fast` | 启用 exact-hash、minimap2 哈希预过滤、缺失位点 minimap2 精修，以及面向低置信度位点的定向 `blastn` 回退。 | 日常 FASTA 组装分型 |
| `ultrafast` | 基于 `fast`，进一步偏向速度，使用代表序列主比对、严格救援和第二遍定向补救。 | 大批量样本，最看重吞吐量 |
| `balanced` | 启用 exact-hash、minimap2 哈希预过滤，以及面向低置信度位点的定向 `blastn` 回退。 | 在速度和复核能力之间求平衡 |

### 环境变量

| 变量 | 说明 | 默认值 |
| --- | --- | --- |
| `GMLST_MINIMAP2_FASTA_SPEED_PROFILE` | 控制 minimap2 FASTA 速度档位，可选 `default`、`fast`、`ultrafast`。 | `default` |
| `GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI` | 控制 `ultrafast` 第二遍的位点预算，可设为 `adaptive` 或整数。 | `adaptive` |
| `GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS` | 对 FASTQ cgMLST 自动提升 KMA 每样本线程数。设为 `1` 可关闭。 | `8` |
| `GMLST_CGMLST_KMA_FASTQ_MEM_MODE` | 为 FASTQ cgMLST 启用 KMA `-mem_mode`。 | `1` |
| `GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI` | `-mem_mode` 后最多对多少个 `closest` 位点执行严格 KMA 复查。 | `64` |
| `GMLST_CGMLST_PREFILTER_MAX_LOCI` | 预过滤自动跳过阈值。设为 `0` 表示总是尝试预过滤。 | `3000` |
| `GMLST_CGMLST_EXACT_HASH_PREFILTER` | 启用 chew 风格 DNA exact-match 预判。 | `0` |
| `GMLST_CGMLST_MINIMAP2_HASH_PREFILTER` | 启用 minimap2 FASTA 的实验性 hash-first 预过滤。 | `0` |
| `GMLST_CGMLST_CDS_PREDICTION_MODE` | 控制 Pyrodigal CDS 模式，可选 `single` 或 `meta`。 | `single` |
| `GMLST_CGMLST_CDS_TRAINING_FILE` | 指定固定的 Pyrodigal 训练文件路径。 | 未设置 |
| `GMLST_CGMLST_CDS_CLOSED_ENDS` | 控制 Pyrodigal closed-end 预测行为。 | `0` |
| `GMLST_CGMLST_CDS_COORDINATES_OUT` | 全局导出预测 CDS 坐标 TSV。 | 未设置 |
| `GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI` | 控制二次精修阶段允许进入的缺失位点上限。 | `0` |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND` | 为低置信度位点启用定向回退后端，可选 `none`、`blastn`、`kma`、`minibwa`、`nucmer`、`strobealign`。 | `none` |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI` | 限制进入回退确认阶段的位点数量。设为 `0` 表示不限。 | `300` |
| `GMLST_TMPDIR` | 覆盖临时文件目录。 | 系统临时目录 |

### 示例
```bash
gmlst typing cgmlst -s vparahaemolyticus_3 sample.fna
gmlst typing cgmlst sample.fna                    # 自动检测物种和方案
gmlst typing cgmlst --guess assemblies/*.fna      # 混合物种批处理
gmlst typing cgmlst -s vparahaemolyticus_3 --cgmlst-mode fast sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 --prefilter-k 31 --prefilter-top-n 20 sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 --call-policy chewbbaca --cds-coordinates-out cds.tsv sample.fna
```

### 注意事项
- `typing cgmlst` 的默认后端是 `minimap2`。
- 不指定 `-o` 时，TSV/JSON/pretty 结果输出到 stdout，候选列表、交互提示、进度条和状态信息输出到 stderr，因此可直接使用 shell 重定向和管道（如 `gmlst typing cgmlst ... > results.tsv`）。
- 不带 `-s`/`-n` 时，物种自动检测只用第一个非 FASTQ 样本解析一个方案并应用于全部输入文件；选定方案在首次使用时自动下载。混合物种 FASTA 批处理请加 `--guess`：逐样本检测并按方案/provider 分组，缺失方案自动下载，TSV 每个方案单独成节，无法解析的样本带原因跳过；`--guess` 模式下 FASTQ 样本会被跳过。
- 对 FASTQ 输入，CLI 会把请求的 `-b minimap2` 自动切换到 `-b kma`，并把 `--cgmlst-mode` 当作兼容层选项处理，因为 chew 风格优化主要面向 FASTA 组装输入。
- `--call-policy chewbbaca` 仅支持 FASTA 组装输入，输出与真实 chewBBACA 一致的分类标签（`LNF`、`NIPH`、`NIPHEM`、`ASM`、`ALM`、`PLOT3`、`PLOT5`、`LOTSC`、精确编号与推断新等位基因）。
- 推断新等位基因按每个位点从 `max_known_allele_id + 1` 起做批次唯一编号：某新 CDS 序列首次出现记为 `INF-<new_id>`，同批次后续样本出现完全相同序列记为 `<new_id>`，不同新序列依次记为 `INF-<new_id + 1>`，彻底避免 MST/暴发聚类中的假碰撞。默认开启 `--chew-cds-gate`，非精确命中按坐标匹配预测 CDS 并基于 `mode_len ± 20%` 判定 `ASM`/`ALM`；使用 `--no-chew-cds-gate` 可关闭 CDS 门控。
- **多拷贝位点进入 `gmlst visual` MST 时的处理规则**：
  - `23*`（默认策略同等位基因多拷贝）：自动去掉末尾 `*`，与单拷贝 `23` 距离为 **0**；
  - `1,2`（冲突多拷贝）和 `23,23`（开启 `--count-same-copy`）：默认当作独立等位基因态比较（与单拷贝计 **+1** 差异）；在 `gmlst visual mst` / `matrix` / `locus-diff` 中加上 `--multicopy-as-missing`（或 API 传 `multicopy_as_missing: true`）即可将其按 `NIPH`/缺失处理；
  - `NIPH` / `NIPHEM`（`--call-policy chewbbaca`）：视为缺失标记，默认忽略缺失（距离 **0**），可避免短读长组装折叠导致旁系同源位点产生假 +1 差异。
- 对大型 cgMLST 方案，使用 `-b kma` 或默认 `minimap2` 时通常建议显式提高 `-t`。

---

## tgmlst

执行 scheme-free typing，用于在没有预选公共方案时直接从样本中发现 allele 和 profile。

### 用法
```bash
gmlst typing tgmlst [OPTIONS] SAMPLES...
```

### 选项

| 选项 | 说明 | 默认值 |
| --- | --- | --- |
| `--min-id FLOAT` | 位点聚类的最小序列一致性百分比（`50.0`–`100.0`）。 | `95.0` |
| `--min-cov FLOAT` | 位点聚类的最小序列覆盖度（`0.1`–`1.0`）。 | `0.8` |
| `--min-presence FLOAT` | 样本数 ≥3 时保留核心位点所需的最小检出比例（设为 `0` 输出全部泛基因组位点）。 | `0.95` |
| `--prediction-mode [auto\|single\|meta]` | Pyrodigal 基因预测模式（`auto` 在 ≥20 kb 基因组上共享训练一次单菌模型，短序列自动回退 `meta`）。 | `auto` |
| `--cluster-mode [fast\|sensitive]` | MMseqs2 聚类模式（`fast` = 线性时间 `easy-linclust`，`sensitive` = `easy-cluster`）。 | `fast` |
| `--format [tsv\|json\|pretty]` | 输出格式。 | `tsv` |
| `-o, --output PATH` | 把结果写入文件。 | 无 |
| `--no-header` | 不输出 TSV 表头。 | 关闭 |
| `-q, --quiet` | 仅保留错误输出并关闭进度条。 | 关闭 |
| `--hash-strategy [safe\|fast\|ultra\|strict\|blast]` | 选择 allele 识别使用的哈希策略。 | `safe` |
| `--save-scheme PATH` | 把发现到的 scheme-free 方案写成 JSON，供同项目后续批次复用。 | 无 |
| `--load-scheme PATH` | 在分型前加载已有的 scheme-free 方案 JSON（精确命中通过 Stage-0 哈希跳过聚类）。 | 无 |
| `--stats` | 把流程运行统计（`gmlst-tgmlst-stats-v1`）输出到标准错误（stderr）。 | 关闭 |
| `-j, --jobs INTEGER` | 样本级并行处理数（默认 `1`；未指定 `-j` 但指定了 `-t` 时自动沿用 `-t`）。 | `1` |
| `-t, --threads INTEGER` | MMseqs 聚类与 FASTQ 组装线程数。 | `1` |
| `--assemble-timeout FLOAT` | 覆盖 scheme-free 组装阶段超时时间，单位为秒。 | 无 |
| `--error-report PATH` | 把每个样本的 scheme-free 错误写入 JSON。 | 无 |
| `--fail-on-error` | 只要任一样本失败就返回非零退出码。 | 关闭 |
| `--summary-report PATH` | 把本次 scheme-free 运行摘要写入 JSON。 | 无 |

### 示例
```bash
# 极速核心基因组 de novo 分型，直接对接 gmlst visual 建 MST
gmlst typing tgmlst -j 16 assemblies/*.fna -o tgmlst.tsv
gmlst visual mst -i tgmlst.tsv --format summary

# 关闭核心过滤，保留全部泛基因组位点
gmlst typing tgmlst -j 16 --min-presence 0 assemblies/*.fna -o pangenome.tsv

# 同项目内分批增量复用方案（先保存，后续批次顺序加载并更新）
gmlst typing tgmlst -j 16 --save-scheme outbreak.json batch1/*.fna -o batch1.tsv
gmlst typing tgmlst -j 16 --load-scheme outbreak.json --save-scheme outbreak.json batch2/*.fna -o batch2.tsv

# 支持双端 FASTQ 自动配对（_R1/_R2、_1/_2、.1/.2）
gmlst typing tgmlst -j 4 -t 4 reads/*_R1.fastq.gz reads/*_R2.fastq.gz -o tgmlst.tsv
```

### 注意事项
- **统一 TSV 格式**：`tgmlst` 输出与 `mlst`/`cgmlst` 完全一致的 `FILE\tSCHEME\tST\tlocus_1\tlocus_2...` 格式（`SCHEME=tgmlst`、`ST=-`、缺失 `-`，位点按自然数值序排列），可直接送入 `gmlst visual` 与 GrapeTree。
- **核心位点默认过滤（`--min-presence`）**：样本数 ≥3 时默认保留在 ≥95% 样本中检出的核心位点，既防止泛基因位点爆炸超过 `gmlst visual` 5,000 位点上限，又能避免附属/单株特有基因拉低暴发 MST 聚类准确度；如需全部泛基因位点，传 `--min-presence 0`。
- **跨数据集可比性说明**：由于 `tgmlst` 没有公共参考数据库，**不同数据集各自独立从头（de novo）跑出的结果不能直接合并比较**（A 批次的 `locus_1` 与等位基因 `1` 同 B 批次毫无对应关系）。需要跨实验室监测、全球溯源或统一 ST/cgST 命名时请使用 `mlst`/`cgmlst`；同项目内分批来样时，请共享并按顺序维护同一份 `--save-scheme` / `--load-scheme` JSON。
- **同批数据重跑的确定性与距离不变性**：同一批数据按相同输入顺序与参数重跑时结果确定（不同 `-j` 并行度输出逐字节一致）。若打乱输入文件顺序或切换聚类/预测参数，位点编号和等位基因号会重新排列，但**同一批菌株的两两等位基因距离与 MST 树形拓扑保持不变**。
- **适用场景**：无公共 cgMLST 数据库的物种、新发/环境菌，或单次暴发事件的现场极速分型（100 株组装基因组 `-j 16` 约 4–10 秒，无需下载建库）。
