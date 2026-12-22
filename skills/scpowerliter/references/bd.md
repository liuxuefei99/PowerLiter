# BD Rhapsody WTA

适用人源 GRCh38、单文库、未混样的 WTA。每个样本单独跑一次 BD Rhapsody 4.0，保留原生结果，再把 RSEC 矩阵和 R2 比对结果整理为下游输入。Targeted、AbSeq、Sample Tags、VDJ、ATAC 和混样库要另配流程。

单库用 `sc.py pair --platform BD R1.fastq.gz R2.fastq.gz`。部分公共数据的两端会重复同一段描述。缺少标准配对标记时，程序在 `Program/inputs/` 核对两端读名、顺序和数量，给工作副本加上 `/1` 和 `/2`，保留序列和质量值。原文件不变。两端序列完全相同、读名不对应或存在相互矛盾的标记时停止。若文件名和读名均无方向标记，必须按 R1、R2 顺序传入。

## 1. 安装和自检

以下操作都在 Linux 服务器完成。用 [BD 官方 Linux 安装包](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/resources/pipeline_install_bundle.html)，核对解压后的版本与 [4.0 发布记录](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/release_notes.html)（2026-09-15）一致。官方下载链接会更新。记录实际安装目录、版本和演示报告，换版本时重新核对参数与标签。此处不分发厂商软件、示例数据或基因组。

在数据盘解压，假设解压出的目录为 `/opt/bd/rhapsodyPipeline-20260915`。BD 自带 CWL 和 STAR。转换脚本另外需要 Python 3.10+、pysam 和 PATH 中的 samtools，建库需要 GNU tar、gzip，pigz 可选。已有可用环境就直接使用。

```bash
set -euo pipefail
mamba create -n sc-bd -c conda-forge -c bioconda python=3.11 pysam samtools
mamba activate sc-bd
python3 -c 'import pysam; print(pysam.__version__)'
samtools --version

export BD=/opt/bd/rhapsodyPipeline-20260915
export ROOT=/srv/sc
mkdir -p "$ROOT/Program"
DEMO=$(mktemp -d "$ROOT/Program/bd-demo-XXXXXXXX")
(
  cd "$DEMO"
  export TMPDIR="$DEMO" TEMP="$DEMO" TMP="$DEMO"
  "$BD/rhapsody" pipeline --help
  "$BD/rhapsody" pipeline --no-parallel --outdir "$DEMO/results" "$BD/test_files/test_smallDemo.yml"
)
```

BD 将这个无 Docker 安装包标为实验版。先确认演示无错误且生成了指标和 HTML 报告。演示只检查软件安装，项目样本还要单独验收。

## 2. 从 10x GRCh38-2020-A 建立 BD 参考

在主环境中用同一份 `refdata-gex-GRCh38-2020-A` 生成 36,601 行模板。脚本逐行核对 GTF 和 STAR 索引。已有核验过的纯 GEX 模板时，将 `GEX` 指向该文件并跳过生成命令。若手头有带抗体的 10x 矩阵，可追加 `--features /path/to/features.tsv.gz` 校验其中的基因行。

```bash
export TX=/ref/refdata-gex-GRCh38-2020-A
export BDREF=/ref/bd
export GEX=/ref/2020-A.gex.tsv.gz
python3 scripts/gex_template.py --reference "$TX" --output "$GEX"
```

切到本技能根目录执行。`--target` 必须是尚不存在的新目录。线程和内存按服务器分配调整，示例使用 16 线程、128 GiB 的 STAR 建库上限。

```bash
python3 scripts/bd_reference.py \
  --source "$TX" --target "$BDREF" --target-features "$GEX" \
  --rhapsody "$BD/rhapsody" --threads 16 --memory-gib 128 --sjdb-overhang 100
```

BD 用 `gene_name` 区分计数对象。[官方自定义参考规范](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/setup/input/reference_files.html)允许设置 `gene_name=gene_id`。脚本在衍生 GTF 上做这一项变换，保留原始 contig、坐标、转录本和基因 ID。不会二次筛选生物类型、合并同名基因或改写原始注释。导出时按模板恢复基因名和顺序。

将 `references.bd_ref` 指向生成的目录。保留其中的 `BD_GRCh38-2020-A.tar.gz`、`features.tsv.gz`、`reference.chrnames.txt` 和 `reference_provenance.json`。建索引和比对的 STAR 版本分别记录，允许不同。索引不兼容时再用当前 BD 随包 STAR 重建。下游沿用原始 `genes/genes.gtf`。

## 3. 逐库定量

下面是 BD 分支所用的配置片段。`read_pairs` 改成该文库所有 lane 合计的实测读对数，一对 R1/R2 计一次。保留原始文件名，在 `pairs` 中按 R1、R2 顺序明确列出每对文件。来自不同生物文库的读对分开建样本。文件名使用英文字母、数字、下划线或短横线，后缀为 `.fastq.gz` 或 `.fq.gz`。同一次运行的文件名不能重复。

```json
{
  "root": "/srv/sc",
  "threads": 16,
  "references": {
    "transcriptome": "/ref/refdata-gex-GRCh38-2020-A",
    "bd_ref": "/ref/bd"
  },
  "tools": {"rhapsody": "/opt/bd/rhapsodyPipeline-20260915/rhapsody"},
  "samples": [{
    "id": "S01", "donor": "D01", "platform": "bd", "read_pairs": 12345678,
    "pairs": [[
      "/srv/sc/raw/S01/S01_S1_L001_R1_001.fastq.gz",
      "/srv/sc/raw/S01/S01_S1_L001_R2_001.fastq.gz"
    ]]
  }]
}
```

正常分析时把上面的字段合入项目完整配置，保留其他参考和下游参数。总控检查 FASTQ 完整性、配对和总读对数。首批只放一个代表性文库，在技能根目录运行定量并核验。

```bash
python3 scripts/sc.py run --config /srv/sc/config.json --stage count
python3 scripts/sc.py verify --config /srv/sc/config.json --stage count
```

单独排查 BD 环境时可使用以下命令。它检查路径、软件、参考和样本目录，不读取 FASTQ 全文、不创建样本结果。

```bash
python3 scripts/bd.py --config /srv/sc/config.json --sample S01 --preflight
```

总控调用同一条命令去掉 `--preflight`，先执行 CWL `--validate`，再跑 `rhapsody pipeline --no-parallel`。按 [官方参数](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/setup/input/parameters.html)显式生成 BAM、计入内含子、舍弃无法唯一分配到基因的多重比对，并将 `Maximum_Threads` 设置为配置线程数。`Program/work/S01/bd/` 保存 `inputs.json`、临时目录和 `native/`。若 BD 提示文库重复或读对无法识别，在 Linux 核查配对和原始命名，避免强行略过检查。失败后保留现场，脚本拒绝覆盖已有工作和样本目录。

## 4. 验收第一个样本

```text
out/S01/
  outs/
    raw_feature_bc_matrix/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
    filtered_feature_bc_matrix/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
    possorted_genome_bam.bam
    possorted_genome_bam.bam.bai
    *_Metrics_Summary.csv
    *_Pipeline_Report.html
    bd_matrix_validation.json
    validation.json
  bd_native/
    *_Bioproduct.bam
    <原生 BAM 索引>
    raw_RSEC_MEX/*_RSEC_MolsPerCell_Unfiltered_MEX.zip
    filtered_RSEC_MEX/*_RSEC_MolsPerCell_MEX.zip
```

- [RSEC 矩阵](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_datatables.html)按 36,601 个基因 ID 导出，未观测基因补零行。保留 BD 的十进制 Cell Index，无 `-1` 后缀。raw 只包含至少有 10 条读段的标签。核对基因和细胞的 UMI 总量、filtered 细胞集合及每个细胞与 raw 的 UMI 一致性。
- [原生 BAM](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_bam.html)仅含 R2 比对。兼容 BAM 以字符串表示原有 CB，按 `MR → UR`、`MA → UB` 保存 UMI。仅对确认的基因 ID 或带 `__introns_` 前缀的 ID 生成 GX。反义和多基因歧义读段保留 XF，不指定 GX。多重比对的非首条记录可以没有 MA/CN。脚本逐条检查坐标、标签和索引，要求 `CN=T` 集合与 filtered 完全相等。
- [原生指标](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/outputs/outputs_metrics_summary.html)中的读对总数、mRNA 细胞数、每细胞基因数与分子数中位数须与实测或矩阵一致。`validation.json` 的 `passed=true` 仅表示结构检查通过。先复核有效标签率、唯一比对率、有效读段占比、细胞内读段占比及线粒体 UMI 比例，再决定是否批量处理。
- 进入 velocyto 和 Numbat 前，用首个真实样本检查十进制 barcode 在各输出中的对应关系，并核对剪接层与等位计数是否实际可用。不要把兼容文件名当成这两步已经通过的证据。
