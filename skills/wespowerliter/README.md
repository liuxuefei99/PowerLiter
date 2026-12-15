# WESpowerLiter

肿瘤全外显子测序（WES）分析。核对样本与对照，生成 Linux 分析脚本，整理体细胞变异、拷贝数和多区域取样结果。

[下载 ZIP](https://github.com/liuxuefei99/knowledge-base/releases/download/wespowerliter-2026.12.15/wespowerliter.zip)　·　[安装](https://github.com/liuxuefei99/knowledge-base#安装)　·　[设计表模板](examples/design.tsv)　·　[SKILL.md](SKILL.md)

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

安装包提供样本核对与变异比对脚本。其余模块指导助手根据项目生成或检查脚本，分析软件与参考资源需在 Linux 环境中准备。请在授权服务器处理真实数据。
