# 从一对 FASTQ 开始

适用于人类 Illumina 双端 WES，参考组装为 GRCh38。每个样本一对压缩 FASTQ。多 lane、多文库或多区域项目先做[样本核对](samples.md)，保留读组和文库信息。

## 1. 告诉助手文件在哪里

```text
$wespowerliter 在 Linux 上检查 /work/exome/raw/T01 里的 R1 和 R2。
项目目录用 /work/exome。先找现有软件和 hg38 参考文件。
告诉我缺哪些、下载多大、装在哪，以及现在可以跑到哪一步。
```

助手先确认样本角色、参考版本和本次任务。R1、R2 是同一个样本的两端。若有匹配正常对照，另给一对文件。已有 BAM 时先核实其来源、读组、索引和校正状态，再按[现有项目流程](workflow.md)继续。

## 2. 生成项目计划

在 Linux 服务器的 `wespowerliter/` 技能目录运行。以下路径为示例，替换为自己的路径。输入文件可以在项目外，脚本不移动原件。命令使用 Bash 4+ 和 Python 3.10+。

```bash
P=/work/exome
python3 scripts/start_wes.py --project "$P" --sample T01 \
  --r1 "$P/raw/T01/T01_R1.fastq.gz" --r2 "$P/raw/T01/T01_R2.fastq.gz"
CFG="$P/plan/config.sh"
```

**有匹配对照时**，用下面的命令代替上面的单样本命令。捕获区域由测序方提供，须与试剂盒版本、参考组装和染色体名称相符。输入为未压缩的 `.bed`，0 基半开区间。

```bash
P=/work/exome
python3 scripts/start_wes.py --project "$P" --sample T01 \
  --r1 "$P/raw/T01/T01_R1.fastq.gz" --r2 "$P/raw/T01/T01_R2.fastq.gz" \
  --normal N01 --normal-r1 "$P/raw/N01/N01_R1.fastq.gz" --normal-r2 "$P/raw/N01/N01_R2.fastq.gz" \
  --targets "$P/capture/kit.hg38.bed" --threads 4 --out "$P/paired-plan"
CFG="$P/paired-plan/config.sh"
```

计划目录中的 `PLAN.md` 列出完整路径、缺失项和下一步命令。`config.sh` 给随附脚本读取，不用手动 source。重做计划请换新的 `--out`，不要覆盖旧配置。项目路径、样本名、文件和结果一一对应。

| 选项 | 默认值 | 什么时候改 |
| --- | --- | --- |
| `--env` | `$P/env` | 已有工具环境时传入前缀，如 `/opt/envs/wes`，不用加 `/bin` |
| `--refs` | `$P/refs/hg38` | 有共享参考库时指定存放下表文件的目录 |
| `--targets` | 留空 | 只有比对时可省。进入变异检测前须提供真实捕获 BED |
| `--out` | `$P/plan` | 补齐对照、改路径或复查时改为新的计划目录 |
| `--threads` | `4` | 结合调度器配额设置。工具另有内存和临时空间需求 |

## 3. 检查并补齐软件与参考

```bash
bash scripts/setup_wes.sh "$CFG" all --dry-run
bash scripts/run_wes.sh "$CFG" all --dry-run
```

第一条展示安装和下载计划，第二条展示分析命令。`--dry-run` 不会下载、安装或运行测序工具。预览展示整套资源，实际缺项以 `PLAN.md` 为准。

**软件**　支持 micromamba、mamba 或 conda。若三者都没有，从 [Miniforge 官方发布页](https://github.com/conda-forge/miniforge/releases) 获取匹配 Linux 架构的安装器。在 Linux x86_64 上，可在已核实安装器来源并确认新位置后执行以下命令。

```bash
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
export PATH="$HOME/miniforge3/bin:$PATH"
python3 --version
```

[Bioconda](https://bioconda.github.io/) 核心环境包含 fastp、BWA 0.7.19、Samtools、GATK 4.6.2.0、OpenJDK 17、BCFtools、HTSlib 和 Python 3.10。安装入口优先查找现有程序。若环境目录存在且不完整，换新 `--env`，不会直接改写已有环境。检查现有程序的实际版本，保留工具与命令记录。

**参考**　[文件清单](hg38.tsv) 给出每个文件的 Google Cloud Storage 地址、对象版本、精确字节数和本地文件名。默认在 Linux 服务器直连来源，拒绝 Windows 和 WSL。不要使用经过 Windows 的代理或挂载目录。原始数据、参考及输出始终在授权服务器上处理。

| 阶段 | 补齐内容 | 空目录新增占用 |
| --- | --- | ---: |
| 比对与校正 | `Homo_sapiens_assembly38.fasta`、FAI、DICT、BWA 索引和 ALT、dbSNP 138、Mills indels 及 TBI | 10.47 GB |
| 体细胞变异 | `af-only-gnomad.hg38.vcf.gz` 与 TBI | 3.19 GB |
| 正常样本面板 | `1000g_pon.hg38.vcf.gz` 与 TBI，按项目适用性选择 | 18.81 MB |

以上容量不含软件、BAM 或临时文件。BWA 使用 Broad 提供的 `.fasta.64.*` 对象，存为同一 FASTA 前缀的 `.fasta.*`。已存在的同名文件只核对大小，不验证来源。若已有不同版本的参考或索引，请另选空目录。不要拼接不同来源的索引。自行准备的参考必须确认坐标、字典、资源和捕获设计一致。

授权后选择缺少的部分执行。`install` 只准备核心工具，`refs` 按当前设计补齐参考，`all` 一次完成两者。对于配对项目，`pon` 是可选操作，先核对[面板适用性](https://gatk.broadinstitute.org/hc/en-us/articles/360035890631-Panel-of-Normals-PON)。

```bash
bash scripts/setup_wes.sh "$CFG" all
```

## 4. 按样本设计运行

| 情况 | 命令 | 输出 |
| --- | --- | --- |
| 仅质控 | `bash scripts/run_wes.sh "$CFG" qc` | `1.clean/` 下的读段、HTML 和 JSON |
| 已完成质控 | `bash scripts/run_wes.sh "$CFG" map` | `2.ReadMap_hg38/` 下的排序、重复标记、BQSR BAM 与索引 |
| 已完成比对且有对照及 BED | `bash scripts/run_wes.sh "$CFG" call` | `3.Mutect38/` 下的 Mutect2、方向偏倚模型、过滤 VCF 与逐等位基因表 |
| 从头运行 | `bash scripts/run_wes.sh "$CFG" all` | 一对读段到 BQSR，两对读段且有 BED 时继续运行配对 Mutect2 |

两对文件缺 BED 时分别跑 `qc` 和 `map`。补齐后使用同一项目根、样本 ID 和输入路径另建计划，再运行 `call`。使用[已知位点做 BQSR](https://gatk.broadinstitute.org/hc/en-us/articles/4405443632539-BaseRecalibrator)，调用后运行 [FilterMutectCalls](https://gatk.broadinstitute.org/hc/en-us/articles/30332021620379-FilterMutectCalls)。视项目需要另做污染估计、覆盖度及样本身份检查。

**确认只有肿瘤样本**　若明确需要 [Mutect2 单肿瘤候选](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2)，在单样本计划中也提供 `--targets`，先完成 `map`，再运行以下两条。此入口要求 gnomAD 和适用的 PoN。缺少匹配对照时，候选中仍可能含胚系变异。结果独立保存在 `3.Mutect38_tumor_only/`，不能用于配对交集。

```bash
bash scripts/setup_wes.sh "$CFG" tumor-only-refs
bash scripts/run_wes.sh "$CFG" tumor-only
```

**配对项目增加第二个调用器**　[Manta](https://github.com/Illumina/manta/blob/master/docs/userGuide/README.md) 与 [Strelka](https://github.com/Illumina/strelka/blob/v2.9.x/docs/userGuide/README.md) 使用独立的 `$P/env-strelka`，可用 `WES_STRELKA_ENV` 指向已有专用环境。旧版 Python 2.7 只用于此分支。完成配对比对后运行，以下比较命令使用上例的 T01，需同时完成 Mutect2。

```bash
bash scripts/setup_wes.sh "$CFG" strelka
bash scripts/run_strelka.sh "$CFG"
python3 scripts/caller_support.py \
  --mutect2 "$P/3.Mutect38/T01/T01.Mutect2.PASS.tsv" \
  --strelka "$P/3.1.Strelka/T01/T01.Strelka.PASS.tsv" \
  --out "$P/3.Mutect38/T01/T01.support.tsv"
```

运行失败先看具体报错。核心脚本只复用完成记录和文件状态匹配的阶段，不覆盖残缺输出。Strelka 需要新的输出目录。保留已完成的文件，先查清失败原因和已运行任务。输入、软件版本、参数或参考改变时应另选项目输出位置。

## 5. 继续分析

`all` 只覆盖上表的核心流程。参照[下游分析的输入、方法与结果](../README.md#下游分析)，选择 MSI、CNV/LOH、突变谱、HLA 分型、新抗原预测或多区域克隆演化。按模块核对资源和样本设计，列出缺少的软件、许可数据库及样本信息，再生成项目脚本。单个肿瘤取样点不做多点演化分析。
