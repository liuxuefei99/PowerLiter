# 自动准备参考

在原生 Linux 数据服务器运行。第一份文库需要空间存放压缩包、解压后的基因组、分相面板和平台索引。后续文库复用同一安装目录。所有下载由 Linux 直连，网络失败时保留现场，不经 Windows 或 WSL 中转。

## 自动准备哪些文件

| 用途 | 来源与处理 |
| --- | --- |
| 三平台定量 | 下载 [10x GRCh38-2020-A](https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz)，解压后复用 Cell Ranger 索引。缺少 FASTA 索引时调用 `samtools faidx` |
| BD、GEXSCOPE | 从同版 GTF 和 STAR 的 `geneInfo.tab` 生成 36,601 行模板。按所选平台运行 [BD 建库](bd.md) 或 [CeleScope 建库](singleron.md)。最终矩阵按模板核对基因 ID、名称和顺序 |
| velocyto | 从 [UCSC hg38 的 rmsk.txt.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/) 提取 RepeatMasker 区间，保留参考内的 contig。起点从 0 基换成 1 基，终点数值及链方向保持不变，生成[九列掩码 GTF](https://velocyto.org/velocyto.py/tutorial/cli.html) |
| cellsnp-lite | 从 [cellSNP 的 SNPlist](https://sourceforge.net/projects/cellsnp/files/SNPlist/) 下载 `genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz`。主站超时时切换 SourceForge 镜像，保持 AF5e4 版本 |
| Numbat 分相 | 使用 [Numbat 官方 1000G hg38 面板](https://kharchenkolab.github.io/numbat/articles/numbat.html#installation)。取出 1–22 号染色体 BCF 和 CSI，缺失的 CSI 用 bcftools 或 pysam 建立。Eagle 和遗传图谱由[软件安装步骤](installation.md)准备 |

STAR 建索引与比对使用的版本可以不同。只有工具实际无法读取索引时才需要针对该平台重建。

## 复用已有文件

用 `--prefix` 或 `SCPOWERLITER_HOME` 指定安装目录。默认在当前目录下的 `scpowerliter-resources/`。优先查找安装目录里 `site.json` 的 `references` 路径，再查 `SCPOWERLITER_REFS`、安装目录下的 `refs/`、`/ref` 和 `/srv/refs`。例如已有共享资源，可以先设置

```bash
export SCPOWERLITER_REFS=/srv/shared/refs
```

典型目录如下。只需准备会用到的部分，缺少的文件由程序在安装目录下补齐。加 `--no-install` 后只查找现有资源，缺少时返回相应名称和路径。

```text
refs/
├── refdata-gex-GRCh38-2020-A/
├── 2020-A.gex.tsv.gz
├── BD_GRCh38-2020-A/
├── celescope-GRCh38-2020-A/
├── hg38_rmsk.gtf
├── genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz
└── 1000G_hg38/
```

## 网络受限时

如果 Numbat 的默认 ZIP 链接失效或返回网页，程序会从 [Numbat 团队发布的 Docker Hub 镜像](https://hub.docker.com/layers/pkharchenkolab/numbat-rbase/latest/images/sha256-27d1ab4fba1a81ebe2d0a7191828c95f0a6ea8e9ee819a4534dc7000c31bb4e8) 中单独获取面板所在的数据层，压缩后约 17.92 GB。请给压缩层和解压文件都留足空间。程序按 [Registry 协议](https://docs.docker.com/reference/api/registry/latest/)核对固定清单和数据层摘要，仅读取 `/data/1000G_hg38/` 中 1–22 号染色体的 BCF 与 CSI。无需启动容器，镜像中的程序和 SNP 文件均不使用。

如果 Linux 服务器无法访问 `pklab.med.harvard.edu`、`auth.docker.io` 或 `registry-1.docker.io`，可以在 `site.json` 的 `references.paneldir` 填入已有的 Linux 面板目录。目录下应直接包含 `chr1.genotypes.bcf` 至 `chr22.genotypes.bcf`。如果只缺索引，程序会在自己的工作目录建立链接并补齐索引。

也可以通过环境变量指定同一资源的 HTTPS 镜像，或 Linux 服务器上的原始压缩包绝对路径。显式指定面板来源后不会切换到 Docker Hub。只需设置受影响的项目。不要把带凭据的链接写入样本表。

```bash
export SCPOWERLITER_GEX_URL=/srv/archives/refdata-gex-GRCh38-2020-A.tar.gz
export SCPOWERLITER_RMSK_URL=/srv/archives/rmsk.txt.gz
export SCPOWERLITER_VCF_URL=/srv/archives/genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz
export SCPOWERLITER_PANEL_URL=/srv/archives/1000G_hg38.zip
```

下载缓存位于安装目录的 `refs/downloads/`。若服务端提供可用的文件版本标识并支持范围请求，重新执行时会从中断处继续。否则从头获取该文件。构建中的文件放在临时目录，完整后才交给下游。已有完整参考不会被覆盖。若已有文件本身错误，请在配置中指定经核实的替代文件或新目录。
