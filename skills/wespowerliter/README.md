# WESpowerLiter

人类肿瘤全外显子测序（WES）。给出 Linux 上的 FASTQ 路径，检查配对、软件和参考文件，按样本设计运行质控、比对和变异检测。

[下载 ZIP](https://github.com/liuxuefei99/knowledge-base/releases/download/wespowerliter-2026.12.15.1/wespowerliter.zip)　·　[安装](https://github.com/liuxuefei99/knowledge-base#安装)　·　[从 FASTQ 开始](references/quickstart.md)　·　[设计表模板](examples/design.tsv)

## 新项目

```text
$wespowerliter 检查 /work/exome/raw 下的 FASTQ，项目目录用 /work/exome。
先复用服务器已有的软件和 hg38 参考，列出缺项、目标路径和安装下载命令。
```

| 交付文件 | 可以运行到哪一步 |
| --- | --- |
| 一个样本的 R1 和 R2 | fastp、BWA、排序、标记重复、BQSR，输出 BAM 和索引 |
| 已确认单肿瘤，另有捕获 BED、gnomAD 和正常样本面板 | 可单独运行 Mutect2 肿瘤模式，输出候选变异 |
| 肿瘤和匹配正常对照各一对，另有捕获 BED | 配对 Mutect2，可加 Manta、Strelka 并比较两种结果 |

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
| Linux 上的 WES 项目 | [按已有数据选择分析起点](#项目分析) |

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

## 项目分析

```text
$wespowerliter 按项目的 design.tsv 检查 Linux 上 raw/ 目录中的双端文件。
列出缺失项，给出每组肿瘤和对照的 Mutect2、Strelka 脚本。先不提交任务。
```

| 模块 | 内容 |
| --- | --- |
| [流程与调度](references/workflow.md) | fastp、BWA、BQSR、资源检查和断点恢复 |
| [变异与注释](references/variants.md) | Mutect2、Strelka、ANNOVAR、MAF |
| [拷贝数与 MSI](references/copy-number.md) | FREEC、CNVkit、FACETS、PureCN、LOH |
| [新抗原](references/neoantigens.md) | VEP、HLA 分型和 pVACseq 的输入核对 |
| [作图与演化](references/evolution.md) | maftools、SBS96、MesKit 和 CCF |

注释、拷贝数、MSI、HLA、新抗原及演化分析由助手按项目生成或检查脚本。真实数据仅在获授权的 Linux 服务器上处理。
