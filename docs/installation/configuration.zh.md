# 配置参考

`gmlst` 的配置主要分三类，CLI 参数、环境变量、本地缓存。实际使用时，像后端、方案、线程数、输出路径这类单次运行参数，更适合放在 CLI 里。像后端调优、提供方接口地址覆盖、临时文件目录这类跨多次运行都想复用的设置，更适合用环境变量。缓存则负责保存已下载方案和已构建索引，方便重复运行。

本页只记录当前代码中真实实现的配置项。缓存根目录默认使用共享数据目录（`~/.local/share/gmlst`），可通过 `GMLST_CACHE_DIR` 环境变量设置，或通过命令行 `--cache-dir` 单次覆盖。

## 配置模型概览

### CLI 参数

常见示例：

```bash
# 为单次运行选择方案、后端和线程数
gmlst typing mlst -s saureus_1 -b blastn -t 8 sample.fasta

# 仅对当前命令覆盖缓存目录
gmlst scheme list --cache-dir /data/gmlst-cache

# 提高样本级并行度
gmlst typing cgmlst -s vparahaemolyticus_3 --jobs 4 samples/*.fasta
```

### 环境变量

环境变量适合定义你想在一个 shell 会话里反复复用的默认行为。

```bash
export GMLST_MINIMAP2_FASTA_SPEED_PROFILE=ultrafast
export GMLST_TMPDIR=/scratch/gmlst-tmp
gmlst typing cgmlst -s vparahaemolyticus_3 sample.fasta
```

使用 `gmlst config` 管理环境变量：

```bash
gmlst config show                    # 查看所有变量及当前值
gmlst config env                     # 输出 shell 可 source 的格式
gmlst config set GMLST_TMPDIR /scratch/gmlst-tmp  # 写入 ~/.config/gmlst/env.sh
gmlst config init                    # 在 shell rc 文件中添加 source 行（只需运行一次）
source ~/.config/gmlst/env.sh        # 可选：即使当前 shell 未 source，
#                                      # gmlst 也会自动读取该文件
```

`config show` 会对敏感值做掩码处理：名称形如凭据的变量（`*_API_KEY`、token、secret、密码）只显示前 4 位和后 4 位（如 `abcd****ef01`），较短的值整体显示为 `********`。这可以避免 API key 意外出现在终端日志或截图里。未设置的变量不会被假掩码填充，因此可以直观区分"已设置"和"未设置"。掩码只影响 `config show` 的显示；`config get` 仍输出真实值，因为它面向脚本使用。

`config get` 支持 `--format json`，输出带版本号的信封（`gmlst-config-get-v1`），适合脚本和 AI 智能体读取：

```bash
gmlst config get GMLST_CACHE_DIR --format json
```

返回的 `data` 包含 `name`、`value`、`source` 和 `is_default`。`source` 表示取值来源：`file` 表示当前值与 `env.sh` 配置文件中的 `export` 一致，`env` 表示变量以其他方式设置在环境中，`default` 表示未设置（使用内置默认值，此时 `is_default` 为 `true`）。

### 缓存

缓存中会保存已下载的方案、目录缓存以及后端索引。只要方案和索引已经准备好，常规分型流程就可以在离线状态下重复运行。只有刷新目录、下载新方案这类操作仍然需要联网。

## 环境变量

### 通用

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_TMPDIR` | system temp directory | 覆盖临时文件根目录，目录不存在时会自动创建。适合把大型 FASTQ 验证过程中的临时文件放到更快的 scratch 盘。 | 通用运行时、minimap2 FASTQ 定向验证、输出路径驱动的临时目录处理 |

### 缓存

| 变量 | 默认值 | 说明 | 使用者 |
| --- | --- | --- | --- |
| `GMLST_CACHE_DIR` | `~/.local/share/gmlst` | 覆盖缓存根目录。未设置时使用共享数据根目录：`$XDG_DATA_HOME/gmlst`，未设置时回退到 `~/.local/share/gmlst`。 | 所有 scheme、typing、utils 命令 |

### BLASTN

当前没有实现专门的 BLASTN 环境变量。BLASTN 主要通过 `-b blastn` 和 `-t/--threads` 这类 CLI 参数控制。

### KMA

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS` | `8` | 对 FASTQ cgMLST，如果原本线程数只有 `1`，会自动把每个样本的 KMA 线程提升到更合理的值，并受 CPU 数量限制。设为 `1` 可关闭自动提升。 | `typing cgmlst` 运行时规范化 |
| `GMLST_CGMLST_KMA_FASTQ_MEM_MODE` | `1` | 为 FASTQ cgMLST 启用 KMA `-mem_mode`。这是更快但较宽松的第一遍。 | FASTQ cgMLST with KMA |
| `GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI` | `64` | 在 `-mem_mode` 之后，最多对这么多个 `closest` 位点再用严格 KMA 复查，以恢复 `exact` 调用。设为 `0` 可关闭。 | FASTQ cgMLST with KMA |

### minimap2

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_MINIMAP2_FASTA_SPEED_PROFILE` | `default` | minimap2 FASTA 路径的速度档位。可选值：`default`、`fast`、`ultrafast`。 | minimap2 FASTA、cgMLST FASTA 流程 |
| `GMLST_MINIMAP2_FASTA_EMIT_CIGAR` | `1` | 在 minimap2 的 FASTA 组装比对中输出 CIGAR。设为 `0` 可以减少速度导向流程中的额外工作。 | minimap2 FASTA |
| `GMLST_CGMLST_MINIMAP2_HASH_PREFILTER` | 模式预设 | 在 minimap2 主比对前启用哈希优先的候选缩减。显式设置（`0` 或 `1`）会覆盖 `--cgmlst-mode` 预设。minimap2 代表序列预过滤不受 `GMLST_CGMLST_PREFILTER_MAX_LOCI` 限制。 | cgMLST FASTA、minimap2 prefilter 路径 |
| `GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI` | `0` | 在工作流模式没有覆盖时，控制送入 minimap2 精修阶段的缺失位点上限。`0` 表示关闭。 | cgMLST FASTA、minimap2 refinement |
| `GMLST_CGMLST_MINIMAP2_HASH_LOCI_TOP_N` | `0` | 限制哈希阶段保留下来的位点数量。`0` 表示保持默认行为。 | cgMLST FASTA、minimap2 prefilter 路径 |
| `GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI` | `adaptive` | ultrafast 第二遍的预算。可用 `adaptive`、`auto`、空值，或者非负整数。 | cgMLST FASTA、minimap2 ultrafast 路径 |
| `GMLST_CGMLST_MINIMAP2_REPRESENTATIVE_MAIN_ALIGNMENT` | `0` | 在偏重速度的流程中，只对代表序列执行主比对。 | cgMLST FASTA、minimap2 representative alignment 路径 |

### nucmer

当前没有实现专门的 nucmer 环境变量。通过 `-b nucmer` 选择该后端即可。

### cgMLST 工作流

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_CGMLST_PREFILTER_MAX_LOCI` | `3000` | cgMLST k-mer 预过滤（blastn/nucmer）的自动跳过阈值。方案位点数超过该值时自动跳过 k-mer 预过滤；设为 `0` 关闭阈值。minimap2 代表序列预过滤每个位点只保留一条序列，不受此限制——此前大方案（如 3002 位点的 Enterobase cgMLST）因该限制回退到每样本全库扫描。 | cgMLST prefilter 控制 |
| `GMLST_CGMLST_EXACT_HASH_PREFILTER` | 模式预设 | 在比对前启用 chew 风格的 DNA 精确匹配预判。所有 `--cgmlst-mode` 预设都开启它；设为 `0` 可跳过整个等位基因库的加载与哈希——对合并后达 GB 级的方案至关重要（走代表序列快速路径）。显式值覆盖模式预设。 | cgMLST FASTA exact-hash 路径 |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND` | `none` | 对低置信度位点使用定向回退后端。可选值：`none`、`blastn`、`kma`、`minibwa`、`nucmer`、`strobealign`。 | cgMLST evidence fallback |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI` | `300` | 限制能被送去回退确认的位点数量。`0` 表示不显式限制。 | cgMLST evidence fallback |

### CDS 预测

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_CGMLST_CDS_PREDICTION_MODE` | `single` | Pyrodigal CDS 模式。可选值：`single`、`meta`。 | cgMLST exact-hash 和 chew 风格 CDS 感知流程 |
| `GMLST_CGMLST_CDS_TRAINING_FILE` | unset | 固定 Pyrodigal 训练文件路径。如果未设置且模式为 `single`，gmlst 可以在 exact-hash 流程中自动创建并复用训练文件。 | cgMLST CDS prediction |
| `GMLST_CGMLST_CDS_CLOSED_ENDS` | `0` | 设为真值，例如 `1`、`true`、`yes`、`on` 时，启用 Pyrodigal closed-end 预测行为。 | cgMLST CDS prediction |
| `GMLST_CGMLST_CDS_COORDINATES_OUT` | unset | 把预测得到的 CDS 坐标写到 TSV 文件。作用类似 `--cds-coordinates-out`，但通过环境变量全局生效。 | cgMLST CDS 坐标导出 |

### 提供方

| Name | Default | Description | Used By |
| --- | --- | --- | --- |
| `GMLST_PUBMLST_BASE_URL` | `https://rest.pubmlst.org/db` | 覆盖 PubMLST BIGSdb API 根地址，适合镜像或测试实例。 | `scheme list`、`scheme show`、`scheme download`、`scheme update` |
| `GMLST_DOWNLOAD_DELAY` | `0`（关闭） | 相邻两次 provider HTTP 请求之间的最小间隔秒数（作用于 `scheme update` 的逐 locus 检查和非 aria2c 下载）。如果被提供方限流或封 IP，请调高此值。 | `scheme download`、`scheme update` |
| `GMLST_DOWNLOAD_CHUNK_PAUSE` | `20` | 大方案（超过 500 个文件）分批下载时，批次之间的暂停秒数（防限流保护）。设为 `0` 关闭。 | `scheme download`、`scheme update` |
| `GMLST_DOWNLOAD_RETRY_ROUNDS` | `3` | 批量下载失败后同一运行内的自动重试轮数（应对瞬时 TLS/连接中断）。设为 `0` 立即失败。 | `scheme download`、`scheme update` |
| `GMLST_DOWNLOAD_RETRY_PAUSE` | `60` | 每轮批量下载重试前的暂停秒数。 | `scheme download`、`scheme update` |
| `GMLST_PASTEUR_BASE_URL` | `https://bigsdb.pasteur.fr/api/db` | 覆盖 Pasteur BIGSdb API 根地址。 | `scheme list`、`scheme show`、`scheme download`、`scheme update` |
| `GMLST_PRIVATE_BIGSDB_URL` | unset | 启动时注册一个额外的私有 BIGSdb 提供方。 | 提供方注册、scheme 命令 |
| `GMLST_PRIVATE_BIGSDB_NAME` | `private` | 私有 BIGSdb 的提供方键名。像 `all`、`local` 这类保留名称会被自动规整。 | 提供方注册 |
| `GMLST_PRIVATE_BIGSDB_LABEL` | `Private BIGSdb` | 私有 BIGSdb 提供方的人类可读标签。 | 提供方注册 |

## 缓存配置

### 默认缓存布局

缓存根目录按以下顺序解析（优先级从高到低）：

1. `--cache-dir` CLI 参数
2. `GMLST_CACHE_DIR` 环境变量
3. `$XDG_DATA_HOME/gmlst`，未设置时为 `~/.local/share/gmlst`（默认）

默认位置在所有 conda、pixi、virtualenv 环境之间共享——每个项目和环境复用同一份已下载的方案数据（与 bacmap 等工具一致）。旧版本 gmlst 遗留的缓存（`$CONDA_PREFIX/share/gmlst`、`$VIRTUAL_ENV/.cache/gmlst`、`~/.cache/gmlst`）会在首次运行时自动迁移到共享目录。

典型结构：

```text
~/.local/share/gmlst/
├── pubmlst/
│   └── saureus_1/
│       ├── *.tfa
│       ├── saureus_1.txt
│       └── .meta.json
├── pasteur/
├── enterobase/
├── cgmlst/
├── local/
│   └── custom_1/
│       ├── *.tfa
│       ├── custom_1.txt
│       └── .meta.json
├── _catalog/
│   ├── pubmlst.json
│   └── pasteur.json
└── _indexes/
    └── pubmlst/
        └── blastn/
            └── saureus_1/
```

### 覆盖缓存位置

使用 `--cache-dir` 进行单次命令覆盖，或使用 `GMLST_CACHE_DIR` 进行会话级覆盖。

```bash
# 单次命令覆盖
gmlst scheme list --cache-dir /data/gmlst-cache
gmlst scheme download -s saureus_1 --cache-dir /data/gmlst-cache
gmlst typing mlst -s saureus_1 --cache-dir /data/gmlst-cache sample.fasta

# 会话级覆盖
export GMLST_CACHE_DIR=/data/gmlst-cache
gmlst scheme download -s saureus_1
gmlst typing mlst -s saureus_1 sample.fasta
```

### 在多个 conda 环境间共享缓存

缓存默认位于 `~/.local/share/gmlst`，所有 conda 或 pixi 环境自动共享同一份缓存，无需额外配置。只有需要换一个共享位置时（例如放到大容量数据盘）才设置 `GMLST_CACHE_DIR`：

```bash
export GMLST_CACHE_DIR=/data/gmlst-cache
```

### 离线使用

- 已缓存的方案和索引可以支持重复分型，不需要再次下载。
- `scheme list` 可以读取本地目录缓存。
- `scheme update` 和下载新方案仍然需要网络。

## Provider Endpoints

### 内置默认地址

| Provider | Default URL |
| --- | --- |
| PubMLST | `https://rest.pubmlst.org/db` |
| Pasteur BIGSdb | `https://bigsdb.pasteur.fr/api/db` |

### 自建 BIGSdb 示例

```bash
export GMLST_PUBMLST_BASE_URL="http://127.0.0.1:8000/api/db"
gmlst scheme list -p pubmlst
```

### 私有提供方示例

```bash
export GMLST_PRIVATE_BIGSDB_URL="http://127.0.0.1:9000/api/db"
export GMLST_PRIVATE_BIGSDB_NAME="labdb"
export GMLST_PRIVATE_BIGSDB_LABEL="Lab BIGSdb"

gmlst scheme list -p labdb
gmlst scheme update -s saureus_1 --cache-dir /data/gmlst-cache
```

## CLI 参数和环境变量怎么选

如果一个设置只属于某一次命令，优先用 CLI 参数。如果一个设置想在多个运行之间重复生效，优先用环境变量。

| 更适合 CLI 参数的情况 | 更适合环境变量的情况 |
| --- | --- |
| 本次运行要选方案、后端、输出路径、线程数 | 想把临时目录、提供方地址、minimap2 或 KMA 调优作为默认值 |
| 这一次命令需要单独指定 `--cache-dir` | 想在多次运行或多个环境间共享缓存目录（`GMLST_CACHE_DIR`） |
| 你正在并排比较不同流程 | 你正在维护一个稳定的批处理环境 |

示例：

```bash
# 适合 CLI，单次运行参数
gmlst typing cgmlst -s vparahaemolyticus_3 -b minimap2 -t 16 sample.fasta

# 适合环境变量，会话级默认值
export GMLST_MINIMAP2_FASTA_SPEED_PROFILE=fast
export GMLST_TMPDIR=/scratch/gmlst
gmlst typing cgmlst -s vparahaemolyticus_3 sample.fasta
```

## 配置示例

### 使用 minimap2 ultrafast 处理大型 cgMLST

```bash
export GMLST_MINIMAP2_FASTA_SPEED_PROFILE=ultrafast
export GMLST_CGMLST_EXACT_HASH_PREFILTER=1
export GMLST_CGMLST_MINIMAP2_HASH_PREFILTER=1
export GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI=adaptive

gmlst typing cgmlst -s vparahaemolyticus_3 -b minimap2 --cgmlst-mode ultrafast -t 16 samples/*.fasta -o cgmlst.tsv
```

### 使用 KMA 处理 FASTQ cgMLST

```bash
export GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS=8
export GMLST_CGMLST_KMA_FASTQ_MEM_MODE=1
export GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI=64

gmlst typing cgmlst -s vparahaemolyticus_3 -b kma reads/sample_R1.fastq.gz reads/sample_R2.fastq.gz
```

### 自建 BIGSdb

```bash
export GMLST_PUBMLST_BASE_URL="http://bigsdb.local/api/db"
gmlst scheme list -p pubmlst
gmlst scheme download -s saureus_1
```

### 提供方认证

自 2025 年 1 月起，PubMLST 和 Pasteur BIGSdb 要求对 2024 年 12 月 31 日之后新增的数据进行认证。设置 API key 即可访问最新方案数据：

```bash
# PubMLST（在 pubmlst.org → Preferences → API keys 获取）
gmlst config set GMLST_PUBMLST_API_KEY XXXXXXXX-XXXX-XXXX-XXXX-XXXXXXXXXXXX

# Pasteur BIGSdb（在 bigsdb.pasteur.fr/requesting-api-key/ 申请）
gmlst config set GMLST_PASTEUR_API_KEY YYYYYYYY-YYYY-YYYY-YYYY-YYYYYYYYYYYY

# 让每个新 shell 自动加载（只需运行一次，可重复运行）
gmlst config init

# 在当前 shell 中立即生效
source ~/.config/gmlst/env.sh
```

设置后，`gmlst scheme download` 和 `gmlst scheme update` 会在与 PubMLST 或 Pasteur 通信时自动携带 `Authorization: Bearer <key>` 头。2025 年之前的数据无需 key 即可访问。

### 自定义临时目录

```bash
export GMLST_TMPDIR=/scratch/gmlst-tmp
gmlst typing mlst -s saureus_1 -b minimap2 reads/sample_R1.fastq.gz reads/sample_R2.fastq.gz
```

### 使用 minimap2 加回退确认做性能调优

```bash
export GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND=blastn
export GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI=120
export GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI=500

gmlst typing cgmlst -s vparahaemolyticus_3 -b minimap2 --cgmlst-mode fast -t 12 sample.fasta
```
