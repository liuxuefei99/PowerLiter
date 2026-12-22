# Numbat · 从等位计数到克隆推断

同一供者的两份标本，各做一次 SNP 计数，共用一次分相。每份标本再用自己的表达矩阵和等位表推断 CNV。两库即使出现相同条码，也不合并细胞。

## 输入与分组

- 仅用于人源 GRCh38-2020-A。先核实每个 `id` 对应一个文库，`donor` 由样本表明确给出。混合供者文库须先拆分并重新核对矩阵、BAM 与条码。
- 每库读取 `out/<id>/outs/` 下的 filtered MEX、坐标排序的 `possorted_genome_bam.bam` 和 `.bam.bai`。定量验收还会检查原始矩阵、参考和平台文件。BAM 的 `CB` 必须匹配 filtered 条码，`UB` 为校正后的 UMI。BD 数字条码按字符串保留。
- 对含抗体的矩阵，只取 36,601 行 Gene Expression 的原始整数 UMI。分相与推断都不读取 loom。

### 逐库选择 BAM 标签

默认使用 `CB/UB`。若已核对具体建库方式和 BAM 标签，可在该样本对象中设置 `numbat_tags`。同一供者的不同文库可以用不同标签。

| 平台 | 可选值 | 何时使用 |
| --- | --- | --- |
| 10x | `CB/UB`、`CB/Auto` | 两者均给 cellsnp-lite 提供条码文件，按[软件的 Auto 规则](https://cellsnp-lite.readthedocs.io/en/latest/main/manual.html)，此时 Auto 读取 UB |
| BD | `CB/UB` | 使用数字 Cell Index 与校正 UMI |
| 新格元 | `CB/UB`、`CR/UR` | 仅在原始 CR 可直接匹配 filtered 白名单且 UR 有效时指定 `"numbat_tags": "CR/UR"`。原始标签与校正标签的计数可能不同 |

定量验收保留通用 CB/UB 检查，选用 CR/UR 时另核对这对标签。脚本逐行检查上游生成的 cellsnp-lite 命令与文库次序、BAM、白名单、参考和输出目录是否一致，只在本次运行目录设置对应标签。若本机 cellsnp-lite 不支持指定标签，排查版本和输入，不自动回退。实际参数保存在 `run_pileup.sh` 和分相验收记录中。

## 安装与参考

在 Linux 服务器上准备软件和参考，已有合适版本可直接指定路径。将 `samtools`、`cellsnp-lite` 和 `Rscript` 放进同一个运行环境的 PATH。例如在已激活的分析环境中执行

```bash
conda install -c conda-forge -c bioconda samtools htslib gzip cellsnp-lite r-base=4.4 r-matrix
Rscript --vanilla -e 'install.packages(c("remotes", "optparse", "glue", "stringr", "data.table", "dplyr", "vcfR", "jsonlite", "R.utils"), repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'remotes::install_version("numbat", version="1.5.2", upgrade="never", repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'stopifnot(packageVersion("numbat") == "1.5.2", requireNamespace("Matrix")); cat(system.file("bin", "pileup_and_phase.R", package="numbat", mustWork=TRUE), "\n")'
```

最后一条命令输出 `pileup_script`。使用与包匹配的[官方预处理脚本](https://github.com/kharchenkolab/numbat/blob/main/inst/bin/pileup_and_phase.R)，不改动安装文件。

| 配置项 | 在 Linux 服务器上准备的资源 |
| --- | --- |
| `eagle` | [Eagle 2.4.1](https://alkesgroup.broadinstitute.org/Eagle/) 解压后的可执行文件 `eagle` |
| `gmap` | 同一发行包的 `tables/genetic_map_hg38_withX.txt.gz` |
| `snpvcf` | [cellSNP 的 1000 Genomes Phase 3，hg38，AF5e4](https://sourceforge.net/projects/cellsnp/files/SNPlist/genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz/download)，保留原文件名和 gzip 压缩。项目采用 AF > 0.0005，和 Numbat 教程示例的 AF5e2 不同 |
| `paneldir` | [Numbat 安装页的 1000G hg38 分相面板](https://kharchenkolab.github.io/numbat/articles/numbat.html#installation)，解压到直接包含 `chr1.genotypes.bcf` 到 `chr22.genotypes.bcf` 及配套 `.bcf.csi` 的目录 |

在已有配置的 `references` 内补齐以下五个字段，保留定量所用的 `transcriptome` 等字段。示例路径请换成服务器真实绝对路径。上游脚本用逗号分库并生成 shell 命令，路径限英文、数字、`/`、`_`、`.`、`+`、`-`。

```json
{
  "pileup_script": "/opt/R/library/numbat/bin/pileup_and_phase.R",
  "snpvcf": "/srv/refs/genome1K.phase3.SNP_AF5e4.chr1toX.hg38.vcf.gz",
  "gmap": "/opt/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz",
  "eagle": "/opt/Eagle_v2.4.1/eagle",
  "paneldir": "/srv/refs/1000G_hg38"
}
```

## 按供者运行

在技能目录执行。配置中该供者的所有文库会一起处理。

```bash
python3 scripts/numbat.py --config /srv/sc/config.json --donor D01
```

1. 按配置顺序逐库运行 cellsnp-lite，使用该库指定的标签、`minMAF=0`、`minCOUNT=2`。以供者为标签，Eagle 对 1–22 号染色体逐条分相。检查 VCF 供者、染色体、相位，核对每库白名单、杂合基因型、`0 ≤ AD ≤ DP` 及 `DP > 0`。等位表允许仅覆盖部分细胞，报告未覆盖数量。
2. 推断前仅在内存排除缺少遗传距离的行，记录受影响的行数和位点数。每个库都须保留 22 条常染色体的有效记录。保留能唯一映射且同时出现在 `gtf_hg38` 和 `ref_hca` 的基因符号，排除一符号对应多个基因的行。
3. 分库调用 [run_numbat](https://kharchenkolab.github.io/numbat/reference/run_numbat.html)，使用 `hg38`、包内正常表达参考 `ref_hca`、随机种子 1234、`plot=TRUE` 和 1.5.2 的默认推断阈值。两个并行参数都取配置中的 `threads`。超大样本须先评估聚类内存及 R 层次聚类的规模限制，脚本不会抽样或自动替换算法。

## 查看结果

每个样本的 `out/<id>/Numbat/` 下均可读取 `<id>_allele_counts.tsv.gz` 和 `validation.json`。单库直接保存 `pileup/<id>/` 和 `phasing/`。多库把完整结果集中保存到 `out/<donor>_Numbat_joint/`，每库通过相对符号链接指向自己的等位表和联合验收记录，`joint_phase` 指向共享目录。移动结果时保留这层目录结构。

每个供者的 `phasing/` 至少有 66 个必需文件。按 [Numbat 生成目标 VCF 的方式](https://github.com/kharchenkolab/numbat/blob/main/R/genotyping.R) 和 [tabix 索引规则](https://www.htslib.org/doc/tabix.html)，每条常染色体须保留三份文件。

| 文件后缀（共同前缀为 `<donor>_chr<N>`） | 验收要点 |
| --- | --- |
| `.vcf.gz` | 供者、染色体、排序和输入基因型 |
| `.vcf.gz.tbi` | 用 pysam 按染色体提取，逐行和输入 VCF 对照 |
| `.phased.vcf.gz` | 同一供者和染色体，含有效分相基因型 |

每个文库的 `out/<id>/Numbat_CNV/validation.json` 单独给出 `outcome`。结合该目录的 `log.txt` 读取结果。

| outcome | 判读 |
| --- | --- |
| `CNV_INFERRED` | 已核对末轮 `segs_consensus`、`joint_post`、`clone_post`、`tree_final`、`panel` 及 `bulk_clones_final` 表和图 |
| `NO_CNV_AFTER_PSEUDOBULK_FILTER` | 聚合信号经似然比筛选后没有保留的 CNV |
| `NO_CLONE_AFTER_SIZE_FILTER` | 没有克隆达到细胞数要求 |
| `NO_CNV_AFTER_CELL_FILTER` | 单细胞后验筛选后没有事件可用于建树 |

后三种状态要求返回值与日志一致，并保留对应轮次的聚合表，单细胞筛选还需联合后验表。它们不能证明样本没有 CNV。命令失败或证据不完整会返回非零退出码。

按需复核本技能已生成的结果。下列命令重新读取输入、验收记录和结果文件，不启动分相或推断。

```bash
python3 scripts/numbat.py --config /srv/sc/config.json --donor D01 --check-only
```

再次运行常规命令会复核已完成阶段，并继续缺少的步骤。遇到已有未验收目录会停止。先核实任务是否还在运行，保留现场并检查具体失败原因。替换参考、重做定量或调整供者分组时，请使用独立结果目录。

方法出处见 [Gao 等，Nature Biotechnology，PMID 36163550](https://pubmed.ncbi.nlm.nih.gov/36163550/)。
