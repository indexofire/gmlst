# 物种指纹数据库

指纹数据库支持 `gmlst typing mlst sample.fna`（零参数物种自动检测），通过基因组 k-mer 素描与物种指纹的包含度匹配实现。

## 设计原理

### 仅使用 MLST 方案 (v0.3.2+)

指纹**仅从 MLST 方案构建**（每物种 7 个看家基因）。cgMLST 方案被有意排除：

| 维度 | MLST 来源 | cgMLST 来源 |
|---|---|---|
| 下载时间 | 秒级 | 每方案分钟级 |
| 磁盘占用 | 每方案 KB 级 | 数百 MB |
| 物种区分度 | 足够（看家基因具物种特异性）| 对物种级鉴定无提升 |
| 指纹构建 | 全程 < 5 分钟 | 30+ 分钟（含限流重试）|

**核心洞察**：对于物种*鉴定*（非分型），7 个看家基因与 2000+ 核心基因组基因提供相同的区分度。使用 cgMLST 数据做指纹浪费下载时间和磁盘，且不提升检测精度。

### 物种名称匹配

目录按 organism 字符串精确分组，部分物种在不同 provider 下使用不同名称（如 "Escherichia coli"、"Escherichia spp."、"Escherichia" 三键并存）。包内 `scheme_preferences.json` 为每个编排组携带 `aliases` 别名表：指纹构建时将别名键合并到规范物种（E. coli 由三个近似指纹合一，避免检测恒歧义），`--organisms` 过滤也接受任一别名。`scheme update-fingerprints` 同时优先选择经典（约 7 座）MLST 源——Pasteur 目录将若干 2-5 座的局部方案标为 `mlst`，此类方案因座数过少信号弱而被降权。

### 共有 k-mer 指纹 (v2)

指纹不再取自任意一条等位基因记录。构建时对每个基因座统计全部目录等位基因的采样 21-mer，仅保留至少四分之一等位基因共有（多记录基因座至少 2 条）的 k-mer。等位基因 FASTA 的首条记录可能是高度分化或误标的等位基因；只取首条会使物种包含度趋近于零（例如 *Yersinia enterocolitica* 8081 仅命中方案指纹 9/343 个哈希，检测结果落在无关物种上）。共有 k-mer 在任何主流等位基因中都存在，同时仍保留物种信号；四分之一阈值避免多样性高的方案退化成寥寥数个哈希。指纹数据库格式版本升至 v2；旧的本地数据库会被跳过并回退到随包分发的 v2 数据库，建议运行 `gmlst scheme update-fingerprints` 重建。

## 覆盖范围

146 个物种（PubMLST + Pasteur + Enterobase + cgmlst.org 联合目录中的 MLST 方案持有者；138 个以 v2 共有 k-mer 重建，8 个沿用旧条目）。

完整物种列表包含在打包的数据库文件中：`src/gmlst/data/species_fingerprints.json.gz`（随包分发）。

### 未覆盖物种

目录中无 MLST 方案的物种，包括：

- 仅有 cgMLST/wgMLST 方案的物种（如 Enterobacter hormaechei、Morganella morganii）
- *Vibrio spp.*（其首选 Enterobase 方案需要访问令牌）
- *Plasmid MLST* —— 有意排除：质粒 k-mer 跨物种共享，其指纹会造成假物种命中
- 服务器端数据需要认证或已下线的物种

## 技术参数

| 参数 | 值 | 说明 |
|---|---|---|
| k-mer 长度 | 21 | 规范化（two-bit 编码）k-mer |
| 采样率 | 7 | 每 7 个 k-mer 哈希一次（减小指纹体积）|
| 等位基因选择 | ≥25% 支持 | 至少四分之一目录等位基因共有（多记录至少 2 条）的 k-mer |
| 数据库版本 | 2 | 旧版本本地数据库回退到随包数据库 |
| 评分方式 | 包含度 | |查询 ∩ 指纹| / |指纹| |
| 唯一判定 | top ≥ 0.3 且 top ≥ 2×第二名 | 歧义时列出候选让用户选择 |

## 文件位置

| 位置 | 路径 | 用途 |
|---|---|---|
| 用户构建 | `<缓存>/species_fingerprints.json.gz` | 最新数据 |
| 随包分发 | `src/gmlst/data/species_fingerprints.json.gz` | 安装即用（~1 MB）|
| 格式 | zlib 压缩 JSON | 80 MB 原始 → ~1 MB 压缩 |

## 查找顺序

`typing` 省略 `-s`/`-n` 时的优先级：

1. `<缓存>/species_fingerprints.json.gz`（用户构建，当前格式版本）
2. `src/gmlst/data/species_fingerprints.json.gz`（随包分发，当前格式版本）
3. 交互式提示是否立即构建（仅 TTY，拒绝则 exit 2）

旧格式本地数据库（例如 v1 单等位基因指纹）会被提示跳过，改用随包数据库。

## 下载与多样本行为

### 何时下载方案？

- **不带 `--guess`**（`gmlst typing mlst sample.fna` / `cgmlst`）：物种检测只读取本地指纹数据库。一旦唯一自动选中某方案，或你在交互式候选中选定方案，进入分型流程时会通过 `ensure_scheme` 自动下载缺失方案，无需另行执行 `gmlst scheme download`。
- 若检测存在歧义且 stdin 不是交互终端，gmlst 会在开始下载前以状态码 2 退出并列出候选；请改用 `-s` / `-n` 或交互式重跑。
- **带 `--guess`**：每个样本独立检测物种，选中的缺失方案会在开始分型前自动下载；下载失败的样本会带原因跳过，不会阻塞整批。

### 多个输入文件（`*.fna`）

- **不带 `--guess`**：整个调用只解析一次物种/方案，依据是第一个非 FASTQ（FASTA）样本；随后所有输入文件都使用这同一个方案。若文件属于不同物种，后续样本会被按错误的方案分型，结果不可靠。
- **带 `--guess`（`-g`）**：每个样本独立检测并按 `(scheme, provider)` 路由；相同方案的样本合并分型，每个方案在 TSV 中单独成节，JSON 仍为单一信封，无法解析的样本会打印跳过原因。只要至少一个样本分型成功退出码为 0，否则为 1。`--guess` 与 `-s`/`-n` 及 novel allele/profile 参数互斥；FASTQ 样本因物种检测需要组装序列会被跳过。

```bash
# 单一物种 / 单一方案（按首个 FASTA 自动检测）
gmlst typing mlst sample.fna

# 混合物种批处理：逐样本检测并按方案路由
gmlst typing mlst --guess assemblies/*.fna
```

### 输出与 shell 重定向

- 不指定 `-o/--output` 时，分型结果（TSV、JSON 或 pretty）输出到 stdout；候选列表、交互提示、进度条、状态行、警告和日志都输出到 stderr，因此 stdout 只包含结果数据。
- 因此所有格式都支持 shell 重定向和管道：

```bash
gmlst typing mlst --guess assemblies/*.fna > results.tsv
gmlst typing mlst sample.fna --format json > results.json
gmlst typing cgmlst --guess assemblies/*.fna | head
```

- 由于候选列表和提示绘制在 stderr，重定向 stdout 时交互选择仍可正常使用。`-o PATH` 仍是直接写结果文件的等价方式。

## 重建

```bash
gmlst scheme update-fingerprints -y [-x N]
gmlst scheme update-fingerprints -o "Bordetella pertussis,Staphylococcus aureus"
gmlst scheme update-fingerprints --missing-only  # 仅补充缺失物种，保留已有条目
```

### 注意事项

- 建议配置 PubMLST API key
- 已缓存的方案自动跳过（增量重建）
- 限流服务器可能导致临时失败；重跑即可
