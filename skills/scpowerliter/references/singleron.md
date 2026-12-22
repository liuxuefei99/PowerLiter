# 新格元 GEXSCOPE RNA

适用于已经拆分到单个文库的常规 RNA 数据。在 Linux 数据服务器上操作。先确认试剂盒、R1/R2 方向、建库批次和供体。同一文库的多个测序 lane 可合并，独立建库分别填写。FFPE、5′、混池样本标签、VDJ、空间及其他试剂盒需按各自流程处理。

| 已有材料 | 选择的入口 |
| --- | --- |
| GEXSCOPE V2 配对 FASTQ | `pairs`，使用 CeleScope 2.2.2 进行化学检测与 STARsolo 定量 |
| CeleScope 原生 `S01/outs/` | `native_outs`，保留原始目录，导出标准矩阵并建立 BAM 索引 |
| 已完成的标准 `S01/outs/` 及配套 `validation.json` | 用 `sc.py adopt --stage count` 复核后接续下游 |

GEXSCOPE V2 实测使用 CeleScope 2.2.2、`scopeV3.0.1` 与 `GeneFull_Ex50pAS`。在 Linux 上复核完整文库的定量结果，从同一文库选取 192 个细胞运行下游。loom 和等位计数均覆盖全部 192 个细胞，22 条常染色体分相通过，CNV 推断与复核均返回 `CNV_INFERRED`。正式运行默认使用全部过滤细胞。

## 1. 安装与配置

有原生结果时只需主流程环境中的 `samtools`、同版 10x 参考和 GEX 模板。从 FASTQ 开始时，优先复用符合以下条件的独立环境。新环境可参考 [2.2.2 依赖文件](https://github.com/singleron-RD/CeleScope/blob/v2.2.2/conda_pkgs.txt) 和 [PyPI 发行包](https://pypi.org/project/celescope/2.2.2/)。在数据盘上选择新的环境目录。

```bash
wget -O celescope-2.2.2-conda.txt https://raw.githubusercontent.com/singleron-RD/CeleScope/v2.2.2/conda_pkgs.txt
mamba create -p /srv/envs/celescope222 -c conda-forge -c bioconda --file celescope-2.2.2-conda.txt
mamba activate /srv/envs/celescope222
python -m pip install 'celescope==2.2.2'
python -m pip check
command -v python celescope STAR samtools gzip zcat bash
celescope --version
STAR --version
celescope rna starsolo --help
celescope rna mkref --help
mamba deactivate
```

实测环境使用 Python 3.9、CeleScope 2.2.2 和 STAR 2.7.11a。STAR 版本仅记录，索引可用即可。`tools.singleron_bin` 指向该环境的 `bin`。以下 `python3` 命令均在 SCpowerLiter 主环境运行，脚本会单独调用 CeleScope 环境的 Python 完成化学检测。

直接复制[新格元完整配置](../examples/singleron.json)到项目数据盘，按[软件和参考](setup.md)修改路径。以下片段列出平台相关字段。`read_pairs` 替换为所有 lane 的实际合计数，未知时先用 `sc.py measure` 统计。`star_sort_gib` 仅限制 2.2.2 分支的 BAM 排序内存，另需为基因组索引和比对留出内存。

```json
{
  "root": "/srv/sc",
  "layout": "Singleron",
  "threads": 16,
  "star_sort_gib": 32,
  "tools": {"singleron_bin": "/srv/envs/celescope222/bin"},
  "references": {
    "transcriptome": "/ref/refdata-gex-GRCh38-2020-A",
    "gex_features": "/ref/2020-A.gex.tsv.gz",
    "singleron_ref": "/ref/celescope-GRCh38-2020-A"
  },
  "samples": [{
    "id": "S01", "donor": "D01", "platform": "singleron",
    "chemistry": "GEXSCOPE-V2",
    "pairs": [["/srv/sc/raw_Singleron/S01/r1.fq.gz", "/srv/sc/raw_Singleron/S01/r2.fq.gz"]],
    "read_pairs": 12345678
  }]
}
```

默认交付目录为 `out/S01/outs/`。专门的新格元批次可在配置顶层设置 `"layout": "Singleron"`，全流程改用 `out/Singleron/S01/outs/`。两种布局选其一。

## 2. 准备 36,601 行基因模板和索引

使用与 10x 相同的 `refdata-gex-GRCh38-2020-A`。确认 `reference.json`、`fasta/genome.fa`、`fasta/genome.fa.fai`、`genes/genes.gtf` 和 `star/geneInfo.tab` 齐全。仅缺 FASTA 索引时可在数据服务器执行 `samtools faidx /ref/refdata-gex-GRCh38-2020-A/fasta/genome.fa`。

没有现成的 GEX 模板时，从该参考生成。已有同版 10x 矩阵时，可在命令末尾追加 `--features /path/to/features.tsv.gz`，逐行核对 Gene Expression 的 ID、名称和顺序。输出文件须为新路径。

```bash
python3 scripts/gex_template.py --reference /ref/refdata-gex-GRCh38-2020-A --output /ref/2020-A.gex.tsv.gz
```

**从 FASTQ 定量才需 CeleScope 索引。** 已有的 `singleron_ref` 应包含 `celescope_genome.config`、STAR 索引和配置引用的 FASTA、GTF 等文件。预检核实源文件、染色体名称与长度、基因 ID 和名称。不要将 `transcriptome/star/` 直接填入 `singleron_ref`。

无匹配索引时，把 `singleron_ref` 指向 10x 参考目录外的空目录，运行一次下列命令。脚本链接原版 FASTA 与过滤后的 GTF，提取 `chrM` 基因名称，并在新目录执行 [`celescope rna mkref`](https://github.com/singleron-RD/CeleScope/blob/v2.2.2/celescope/rna/mkref.py)。保留源文件及其链接。

```bash
python3 scripts/singleron.py --config /srv/sc/config.json --build-ref
```

## 3. 单文库定量

```bash
python3 scripts/sc.py inventory --config /srv/sc/config.json
python3 scripts/sc.py preflight --config /srv/sc/config.json --stage count --donor D01
python3 scripts/sc.py run --config /srv/sc/config.json --stage count --donor D01
```

`--donor D01` 会选择该供体的全部文库。做单文库试跑时，试跑配置中只放待验收的文库，另选独立的项目输出位置。

1. 主流程逐对核对 FASTQ。V2 的 R1 为 `C9 L16 C9 L16 C9 L1 U12`，包含三段条码、连接序列和 UMI，至少 72 bp。R2 为 cDNA，至少 50 bp。
2. 每个 lane 使用 [2.2.2 官方检测器](https://github.com/singleron-RD/CeleScope/blob/v2.2.2/celescope/tools/barcode.py) 检测前 10,000 对。该版将 GEXSCOPE V2 称为 `scopeV3.0.1`。预检记录读长分布、各化学型号支持数和三段条码精确命中数。少于 10,000 对、配对不一致、检测型号冲突、目标连接序列支持率不超过一半或三段同时命中数为零时停止。命中率偏低或存在混合信号时，先复查建库记录。
3. 调用 [`celescope rna starsolo`](https://github.com/singleron-RD/CeleScope/blob/v2.2.2/celescope/tools/starsolo.py)，显式设置 `--chemistry scopeV3.0.1 --soloFeatures GeneFull_Ex50pAS`。保留内含子信号，使用该版本的 `EmptyDrops_CR` 细胞识别。不同平台的条码校正、细胞识别和计数归属规则存在差异。
4. 通过 `out_Singleron/S01/outs/` 相对链接访问 `Program/work/S01/S01/outs/` 的原生结果。保留工作目录。将 `Summary.csv` 中的读数和细胞数分别与输入读对总数和过滤条码数核对。

### 接入已完成的结果

**原生 CeleScope 目录**可用下面的条目替换 `samples` 中对应样本，无需提供 `pairs` 和 `singleron_ref`。原目录应有 `raw/` 及 `filtered/` 的 MEX 三件套、`S01_Aligned.sortedByCoord.out.bam`，以及位于 `outs/` 或其上一级的 `S01_report.html`。使用上面的 `preflight` 和 `run --stage count`。

```json
{"id":"S01","donor":"D01","platform":"singleron","native_outs":"/srv/sc/out_Singleron/S01/outs"}
```

也可指向 `S01.<批次>/native/outs`，其中 BAM 与报告的样本 ID 必须仍为 S01。若发现多份 `Summary.csv` 且无法匹配过滤矩阵，用样本字段 `summary_csv` 指定实际的完整路径。原始汇总表遗失时省略 `read_pairs`，记录中保留 `null`。已知 `chemistry` 和 `read_pairs` 时建议填写，便于核验。原生 BAM 和矩阵保留在原处。

**已交付标准目录**可直接执行下列命令。旧版 2.2.2 试跑记录必须提供原始单 lane `pairs`、`read_pairs`、`chemistry` 和匹配的 36,601 行模板。脚本复核文件大小和修改时间、原始输入、计数口径、QC、矩阵及 BAM，保留原 `validation.json`。已有目录不重复执行定量。

```bash
python3 scripts/sc.py adopt --config /srv/sc/config.json --stage count --donor D01
```

## 4. 验收与下游

| 交付文件 | 检查内容 |
| --- | --- |
| `raw_feature_bc_matrix/`、`filtered_feature_bc_matrix/` | 各含 `features.tsv.gz`、`barcodes.tsv.gz`、`matrix.mtx.gz`。按完整 ID 映射到模板，保留同名不同 ID 的基因，缺失行补零。核对逐基因、逐条码及总 UMI，过滤条码均须存在于 raw 且计数一致。 |
| `possorted_genome_bam.bam`、`possorted_genome_bam.bam.bai` | 核实坐标排序、索引、参考和条码标签。优先硬链接 BAM，跨文件系统时复制。请将两端文件视作只读。 |
| `web_summary.html`、`S01_report.html`、`Summary.csv`、`Log.final.out` | 新跑 2.2.2 时保留平台报告、汇总表和 STAR 日志。历史目录仅保留可取得的报告和汇总表。 |
| `validation.json` | 保存平台、参考、化学检测、输入读数、细胞数、UMI 和表达基因统计。主流程另行记录交付验收结果。 |

保留原生条码及其分隔符。不要手工截短条码、添加 `-1` 或用 `CR/UR` 覆盖 `CB/UB`。确认 Numbat 标签对应过滤矩阵，并确保每个过滤条码均有有效的 `CB/UB` 后再生成 loom。按[主流程](../SKILL.md)备齐 RepeatMasker、SNP 位点、遗传图谱、Eagle 和分相参考面板，然后分步执行。供体有多个文库时，Numbat 需使用同一供体的全部对应文库。

```bash
python3 scripts/sc.py run --config /srv/sc/config.json --stage velocyto --donor D01
python3 scripts/sc.py run --config /srv/sc/config.json --stage numbat --donor D01
python3 scripts/sc.py verify --config /srv/sc/config.json --donor D01
```

### 其他 CeleScope 版本

保留 `multi_rna` 的 `sample,starsolo` 兼容入口。V1/V2 需 2.15 及以上的 2.x，V3 需 2.16 及以上的 2.x。该入口使用新版试剂盒名称，仅对读长等做基础预检，未复用 2.2.2 的检测器。按[官方试剂盒定义](https://github.com/singleron-RD/CeleScope/blob/master/celescope/chemistry_dict.py)与[版本变更](https://github.com/singleron-RD/CeleScope/blob/master/doc/CHANGELOG.md)核对条码结构、白名单及 V3 偏移。该分支没有本次 V2 试跑的验收依据，先单独验证后再批量使用。
