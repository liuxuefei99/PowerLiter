# WESpowerLiter

人类肿瘤全外显子测序（WES）分析。可以从双端 FASTQ 开始，也可以用已有的 BAM、VCF 或 MAF 继续做[下游分析](#下游分析)。

[下载 ZIP](https://github.com/liuxuefei99/knowledge-base/releases/download/wespowerliter-2026.12.15.1/wespowerliter.zip)　·　[安装](https://github.com/liuxuefei99/knowledge-base#安装)　·　[从 FASTQ 开始](references/quickstart.md)　·　[设计表模板](examples/design.tsv)

## 分析流程

双端 FASTQ → fastp 质控 → BWA-MEM 比对至 GRCh38 → 排序与标记重复 → GATK 碱基质量校正（BQSR）→ **BAM 和索引**

一对 R1/R2 来自同一个样本。随包脚本能运行到哪一步，取决于是否有匹配正常对照和捕获区域文件（BED）。

| 样本设计 | 运行方式与结果 |
| --- | --- |
| 一个样本 | 默认运行至 BQSR，保留质控报告、校正后的 BAM 和索引。 |
| 肿瘤与匹配正常对照 | 提供捕获 BED 后，运行 Mutect2、方向偏倚建模和 FilterMutectCalls，得到过滤后的 VCF 和 PASS 变异表。 |
| 只有肿瘤，需检测候选变异 | 另备捕获 BED、gnomAD 和正常样本面板（PoN），单独运行 `tumor-only`。候选中可能含胚系变异。 |

配对项目还可以从同一组 BAM 独立运行 **Manta → Strelka2**。将两套结果规范化后，按样本、参考版本、坐标和等位基因[比较两张 PASS 表](#变异比对)，分别保留共同检出和单独检出的变异。

## 下游分析

按研究问题选择模块。WESpowerLiter 核对样本设计、软件和参考资源后，按项目生成或检查脚本。下游脚本单独运行，不包含在 `all` 命令中。

| 分析 | 输入与方法 | 主要结果 |
| --- | --- | --- |
| [MSI](references/copy-number.md#msi) | MSIsensor 比较配对 BAM 中的微卫星位点 | 可评估位点数、不稳定位点数和微卫星不稳定性评分 |
| [CNV / LOH](references/copy-number.md#拷贝数) | 从配对 BAM 和捕获区出发，按需选用 Control-FREEC、CNVkit、FACETS 或 PureCN | 拷贝数增减区段。结合等位基因信息可估计杂合性缺失、肿瘤纯度和倍性 |
| [突变谱与 TMB](references/evolution.md#单样本与队列) | [ANNOVAR 注释与 MAF 汇总](references/variants.md#注释与-maf)，用 maftools 作图 | 突变瀑布图、SBS96 频谱。已知每例可检测区域大小时可计算肿瘤突变负荷 |
| [HLA 分型](references/neoantigens.md#2-对照分型) | OptiType 对匹配正常样本做 I 类分型 | HLA-A、B、C 等位基因及分型质量 |
| [新抗原预测](references/neoantigens.md#3-候选表) | VEP 注释的肿瘤变异和同一病例的 HLA 分型，使用 pVACseq 与本地 MHCflurry | 候选突变肽、对应 HLA、预测结合分值和筛选依据 |
| [多区域克隆演化](references/evolution.md#多点设计) | 同一病例至少两个独立肿瘤取样点及匹配对照。用 MesKit 比较区域间的突变 | 共有与区域特有突变、区域热图，数据充分时可推断演化树 |

### 示例 · 两个肿瘤区域共用一份正常对照

```text
$wespowerliter 核对 /work/exome 下 T1、T2 与正常对照 N 的配对和已有结果。
分别计算两个区域的 MSI 和 CNV/LOH。用 N 做一次 HLA 分型，分别预测 T1、T2 的新抗原。
比较两个区域共有和特有的突变与候选肽。覆盖不足的位点单列，不计为区域特有。
先列出各模块缺少的文件和软件，再生成可以分步运行的 Linux 脚本。
```

## 新项目

```text
$wespowerliter 检查 /work/exome/raw 下的 FASTQ，项目目录用 /work/exome。
先复用服务器已有的软件和 hg38 参考，列出缺项、目标路径和安装下载命令。
```

真实数据只在获授权的 Linux 服务器上处理。`PLAN.md` 列出软件、参考文件、缺失项和下一步命令，`config.sh` 保存项目路径。可以复用已有环境，也可以单独安装核心软件并下载缺少的 GRCh38 资源。捕获 BED 请向测序方索取。

在解压后的技能目录预览一个配对项目。演示只生成计划和命令，不下载参考文件或运行测序软件。

```bash
python3 scripts/start_wes.py --demo --paired --project demo-wes
bash scripts/setup_wes.sh demo-wes/plan/config.sh all --dry-run
bash scripts/run_wes.sh demo-wes/plan/config.sh all --dry-run
```

[真实项目的路径示例和运行命令](references/quickstart.md) · [参考文件及下载来源](references/hg38.tsv)

## 已有结果

| 已有材料 | 可以直接做什么 |
| --- | --- |
| 测序交付清单 | [核对 R1/R2、lane 和肿瘤与对照配对](#样本配对) |
| Mutect2 和 Strelka 的 PASS 表 | [区分共同检出与单独检出的变异](#变异比对) |
| Linux 上的 WES 项目 | [检查已有结果与任务进度](references/workflow.md)，[选择下游分析](#下游分析) |

## 样本配对

同样有两对肿瘤 FASTQ，可能来自两个取样区域，也可能是同一个样本分两条 lane 测序。用[设计表](examples/design.tsv)和[文件名清单](examples/paths.tsv)可以区分这两种情况。

在 Codex 中输入以下指令。使用 Claude Code 时，开头换为 `/wespowerliter`。

```text
$wespowerliter 用自带的 design.tsv 和 paths.tsv 核对样本。
列出每个肿瘤样本的正常对照，说明哪一例有两个独立取样点。
```

也可以在解压后的 `wespowerliter/` 目录运行。两个示例只需 Python 3.10 或更高版本，输入都是虚构的 TSV，无需联网或准备测序文件。

```sh
python scripts/wes_manifest.py --design examples/design.tsv --manifest examples/paths.tsv --out demo-pairs
```

| 病例 | 肿瘤样本 | 匹配对照 | 独立取样点 | 设计判定 |
| --- | --- | --- | ---: | --- |
| DEMO_A | T1、T2 各一对文件 | DEMO_A_N | 2 | 多点，可继续核对演化分析条件 |
| DEMO_B | T 分两条 lane | DEMO_B_N | 1 | 单点，保留常规分析 |

打开 `demo-pairs/WES_tumor_normal_pairs.tsv` 查看 **3 组配对**。`WES_evolution_eligibility.tsv` 列出计划与已配齐的取样点数。另有文件清单、样本表和改名建议，原文件保持不动。

[查看五张表的字段、缺失原因和 Linux 目录用法](references/samples.md)

## 变异比对

[Mutect2](examples/mutect2.tsv) 和 [Strelka](examples/strelka.tsv) 各报告两条变异。第二处坐标相同，替换的碱基不同。

```sh
python scripts/caller_support.py --mutect2 examples/mutect2.tsv --strelka examples/strelka.tsv --out demo-support.tsv
```

| 示例位置 | REF → ALT | 检出工具 |
| --- | --- | --- |
| chr1:101 | A → G | Mutect2、Strelka |
| chr1:202 | C → A | Strelka |
| chr1:202 | C → T | Mutect2 |

两个位置合计 **3 条变异，1 条共同检出**。真实项目须先统一参考、拆分多等位记录并规范化。脚本只比较表格，不读取参考基因组。[查看输入要求](references/variants.md)

两个命令都拒绝覆盖已有结果。再次运行时换一个输出名，或运行 `python scripts/check_examples.py` 在临时目录自测。
