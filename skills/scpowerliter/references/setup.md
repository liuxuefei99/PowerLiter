# 软件、参考和样本表

单个文库只有一对 FASTQ 时，用 [`sc.py pair`](../README.md#一对-fastq-怎么跑) 即可，程序生成配置和样本表。先在 Linux 数据盘进入项目目录，例如

```bash
cd /srv/project
python3 /srv/skills/scpowerliter/scripts/sc.py pair --platform BD S01_R1.fastq.gz S01_R2.fastq.gz
```

首次运行自动[安装软件](installation.md)和[下载参考并建索引](reference-downloads.md)。只准备和检查时加 `--preflight-only`，正式运行时去掉此参数。共用服务器可将软件和参考路径写入 `$SCPOWERLITER_HOME/site.json`，仅填写已有的 `tools`、`references` 和资源配额。

多文库、多个 lane 或接续已有结果，按下文填写 [examples/config.json](../examples/config.json)。示例路径均为 Linux 绝对路径，清单命令从解压后的 `scpowerliter/` 执行。原始组学数据不得经 Windows 或 WSL 下载、暂存或转发。

## 项目目录

```text
/srv/sc/
├── raw/<id>/              10x、BD 的输入文库
├── SCP/<id>_CSP/          可选的同库抗体读段
├── raw_Singleron/<id>/    新格元原始目录，也支持在 pairs 指向其他位置
├── out_Singleron/<id>/    CeleScope 原生结果入口
├── Program/               samples.tsv、logs、status、work
├── out/<id>/              每个样本的四类交付物
└── config.json            这个批次的配置
```

项目根目录须在数据盘，提前核对调度系统、已有任务和剩余磁盘，给参考索引、cell-sorted BAM、厂商工作目录和 Numbat 中间文件留空间。避免把临时文件写到 home。`threads` 是每次启动的线程参数，`memory_gb` 是 Cell Ranger 的内存上限，二者不替代调度系统限额。脚本在同一根目录串行运行，不能识别其他用户或独立提交的外部作业。

## 主环境

已有合适环境可直接用。下面给出 Linux 新环境示例，需先装好 mamba 或用 conda 替代。CeleScope 和 BD 的环境按各自页面单独准备。

```bash
mamba create -n scpower -c conda-forge -c bioconda python=3.10 'numpy<2' 'cython<3' \
  h5py pysam 'samtools>=1.17' htslib cellsnp-lite pip scipy pandas scikit-learn numba matplotlib \
  r-base=4.4 r-matrix
mamba activate scpower
python3 -m pip install --no-build-isolation 'velocyto==0.17.17'
python3 -c 'import pysam, h5py, velocyto; print(velocyto.__version__)'
command -v samtools cellsnp-lite Rscript bgzip tabix
```

velocyto 从源码构建时还需要 C/C++ 编译器及 OpenMP。运行 [Numbat 环境说明](numbat.md#安装与参考) 中的 R 包安装与检查命令，核对实际 R 加载的是 **numbat 1.5.2**。`pileup_script` 使用同一环境里 `system.file` 打印出的路径。将 `cellsnp-lite` 放入 R 子进程继承的 PATH。实际调用里只给它写绝对路径、却不导出 PATH，会使上游生成的脚本找不到它。

## 统一参考

| 字段 | 文件及来源 | 核对项 |
| --- | --- | --- |
| `transcriptome` | [10x 官方 GRCh38-2020-A 包](https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz) | 配到解压后的目录，不填压缩包。保留 `reference.json`、`fasta/genome.fa`、`.fa.fai`、`genes/genes.gtf` 和 `star/` |
| `gex_features` | 用下方命令从原版参考生成 | 新格元和 BD 共用同一份基因行序模板，BD 建索引时传给 `--target-features` |
| `bd_ref` | [用 BD 随包 STAR 另建索引](bd.md) | 同一 FASTA，衍生 GTF 仅调整 gene_name，另需已核验的 36,601 行 10x GEX 表 |
| `singleron_ref` | [用 CeleScope 单独建索引](singleron.md) | 同一 FASTA 与原始 GTF，不再二次过滤 |
| `mask_gtf` | [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables) 导出 Human、hg38、Repeats、RepeatMasker、rmsk、全基因组、GTF | 保留和 FASTA 对应的 contig，解压为九列 GTF，核对 1–22 号染色体、坐标范围和版本 |
| `snpvcf` | [1000 Genomes hg38，AF5e4](https://sourceforge.net/projects/cellsnp/files/SNPlist/genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz/download) | 选 `AF5e4`，和 Numbat 文档的 `AF5e2` 区分 |
| `eagle`、`gmap` | [Eagle 2.4.1](https://alkesgroup.broadinstitute.org/Eagle/) 的可执行文件和 `tables/genetic_map_hg38_withX.txt.gz` | 检查执行权限与 hg38 遗传图谱 |
| `paneldir` | [1000G_hg38 面板](https://kharchenkolab.github.io/numbat/articles/numbat.html#installation) | 目录内直接有 `chr1.genotypes.bcf` 至 `chr22.genotypes.bcf` 及每个 `.bcf.csi` |

先核对组装版本、参考来源、染色体名和长度。只缺 FASTA 索引时在有写权限的 Linux 参考目录执行 `samtools faidx /ref/refdata-gex-GRCh38-2020-A/fasta/genome.fa`。UCSC 掩码中 FASTA 未收录的 contig 不参与坐标核验。不能仅凭“hg38”字样替换注释或面板。

### 第一次生成基因模板

无需已有的单细胞样本。用原版 GTF 的基因顺序与 `star/geneInfo.tab` 逐行比对，生成三列 GEX 表。输出路径不能已存在。

```bash
python3 scripts/gex_template.py --reference /ref/refdata-gex-GRCh38-2020-A \
  --output /ref/2020-A.gex.tsv.gz
```

同一参考只做一次。已有 10x 结果时可以追加 `--features /path/to/features.tsv.gz` 核对基因 ID、名称和行序。抗体行单独保留，不能混入这 36,601 行。

## 10x

从 [Cell Ranger 下载页](https://www.10xgenomics.com/support/software/cell-ranger/downloads) 取得授权的 9.0.0 Linux 包，在软件盘解压，把 `tools.cellranger` 指向其中的可执行文件。按[官方参数](https://www.10xgenomics.com/support/software/cell-ranger/9.0/resources/cr-command-line-arguments)核对建库方式。示例为 3′ v3，16 bp CB 和 12 bp UMI。3′ v2 是 16 + 10，3′ v4 是 16 + 12。其他化学版本不可硬套。

```bash
/opt/cellranger-9.0.0/cellranger --version
/opt/cellranger-9.0.0/cellranger count --help
```

只列 R1/R2。I1/I2 留在原处。脚本按清单顺序在 `Program/work/<id>/` 建标准文件名的软链接，保留源文件。GEX 使用 `--fastqs` 和 `--sample`。抗体联合定量改用 `--libraries`、`--feature-ref`，禁止混用这两组参数。两条路径都启用内含子并生成 BAM。

若 T01 有配对抗体文库，将下面的 `adt` 字段加入 T01 对象。`capture` 依据实验记录填 `standard` 或 `polyA`，不能根据组织名称猜。面板须有真实 id、name、read、pattern、sequence 和 feature_type，后者为 `Antibody Capture`。没有抗体文库就不填这个字段。

```json
{
  "adt": {
    "feature_ref": "/srv/sc/Program/Tag1.csv",
    "capture": "standard",
    "pairs": [["/srv/sc/SCP/T01_CSP/ADT_R1.fastq.gz", "/srv/sc/SCP/T01_CSP/ADT_R2.fastq.gz"]],
    "read_pairs": 12000000
  }
}
```

## 填写配置

- `root`、输入文件和参考均用绝对路径。为兼容上游脚本，路径仅用英文字母、数字、`/`、`_`、`.`、`+`、`-`。`id` 以字母或数字开头，可含下划线和短横线。`donor` 以字母开头，后接字母、数字或下划线。
- `id` 代表一次独立建库。`donor` 指真实供者的项目代号。保留原始组织标签 `source_label` 和核实后的 `tissue`。同一文库多 lane 在 `pairs` 增加行，每行为 [R1, R2]。`read_pairs` 是该文库所有 lane 的合计，GEX 与 ADT 分别填写。真实样本表只保存在服务器。
- 未知读对数时，删去对应的 `read_pairs`，保存为 `draft.json`。下列可选命令逐条检查压缩文件、四行记录、配对名、读长和数量，补齐读对数并输出配置。只在成功后采用新文件。已知总数时可直接使用 `config.json`。
- `run` 会再次核对输入，`preflight` 单独执行适合暂不运行的部署测试。`--stage count` 无需预先安装 Numbat 和 velocyto，配置中仍需列出后续参考的计划路径。

```bash
set -euo pipefail
set -C
python3 scripts/sc.py measure --config /srv/sc/draft.json > /srv/sc/measured.json
python3 scripts/sc.py plan --config /srv/sc/measured.json
```

下游另见 [velocyto 官方用法](https://velocyto.org/velocyto.py/tutorial/cli.html) 和 [Numbat 分相与推断](numbat.md)。
