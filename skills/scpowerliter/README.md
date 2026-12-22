# SCpowerLiter

**1.1.0　·　10x Chromium　·　BD Rhapsody WTA　·　新格元 GEXSCOPE V2**

从配对 FASTQ 到 **36,601 行基因表达矩阵、loom 和 Numbat CNV 结果**。已有定量结果时，可以只补下游。同一供者的多个文库共用一次分相，分别推断 CNV。

[自动安装](references/installation.md)　·　[参考下载与建索引](references/reference-downloads.md)　·　[样本交付](references/acceptance.md)　·　[多库配置](examples/config.json)

## 一对 FASTQ 怎么跑

把 Linux 上的两个文件路径和平台名发给已安装技能的助手。

```text
使用 $scpowerliter 跑新格元，文件在 /srv/project/S01_R1.fastq.gz 和 /srv/project/S01_R2.fastq.gz。
请完成定量、loom 和 Numbat。
```

也可以在原生 Linux x86-64 数据盘执行以下任意一条命令。假设技能解压到了 `/srv/skills/scpowerliter`。

```bash
cd /srv/project
SC=/srv/skills/scpowerliter/scripts/sc.py

python3 "$SC" pair --platform 10x     S01_R1.fastq.gz S01_R2.fastq.gz
python3 "$SC" pair --platform BD      S02_R1.fastq.gz S02_R2.fastq.gz
python3 "$SC" pair --platform 新格元  S03_R1.fastq.gz S03_R2.fastq.gz
```

适用于人源单供者、单文库的常规表达数据。按 R1、R2 顺序传入文件。脚本核对配对关系，统计读对数，生成配置，优先使用现有软件和参考，缺件时自动安装、下载或建索引。

**首次使用**　建议用 Python 3.12，在可联网的 Linux 数据盘运行。10x 缺少 Cell Ranger 时需提供[已授权的 9.0.0 安装包或签名链接](references/installation.md#10x-首次使用)。服务器无法直连数据源时，可指定[同版参考的本地路径或镜像](references/reference-downloads.md#网络受限时)。

完成后查看 `sc-10x-S01/result.json`、`sc-bd-S02/result.json` 或 `sc-singleron-S03/result.json`。默认使用全部过滤细胞。相同命令再次执行会复核已完成结果，出现残缺输出时保留现场并提示查看日志。

| 可选参数 | 用途 |
| --- | --- |
| `--out /srv/project/run01` | 指定本次分析目录，每个独立文库使用不同目录 |
| `--prefix /srv/sc-resources` | 多项目共用软件和参考。也可设置 `SCPOWERLITER_HOME`，默认在当前目录的 `scpowerliter-resources/` |
| `--threads 12 --memory-gb 96` | 指定线程和 Cell Ranger 内存预算，按服务器配额调整 |
| `--preflight-only` | 自动准备环境和参考，检查输入后停止 |
| `--no-install` | 只用已有软件和参考，不下载、不安装 |

## 从哪个入口开始

| 手里的数据 | 处理方式 | 先确认 |
| --- | --- | --- |
| [10x Chromium](references/setup.md#10x) | Cell Ranger 9.0.0，GEX 或 GEX + ADT | 3′ v2 / v3 / v4、同库 lane、抗体捕获方式与面板 |
| [BD Rhapsody](references/bd.md) | BD 4.0 WTA，保留 RSEC 和原生 R2 BAM | 未混样、BD 专用 STAR 参考、数字细胞标签 |
| [新格元 GEXSCOPE](references/singleron.md) | CeleScope 2.2.2 / STARsolo，保留三段条码 | 实测 V2，其他试剂盒需独立验证 |
| [已有结果](references/legacy.md) | 核对 `out` 或 `out_Singleron`，只补缺少的步骤 | 原文库与目录映射、参考、BAM 标签、既有验收记录 |

## 三步分析

**01　定量**

三个平台共用人 GRCh38-2020-A 参考，分别建立可用的索引。原始和过滤矩阵的 36,601 个基因逐行核对 ID、名称和顺序。抗体单独计数。建索引和比对的 STAR 版本可以不同。

**02　velocyto**

用定量 BAM、过滤条码、基因注释和 hg38 重复区掩码生成 loom。检查 spliced、unspliced 和 ambiguous 三层，报告未匹配的细胞数。此处止于剪接计数。

**03　[Numbat](references/numbat.md)**

从同一份定量结果读取原始 UMI 和 BAM。依次做逐库 SNP 计数、供者内 22 条常染色体分相、逐库 CNV 和克隆推断。没有可信事件或克隆也会记录具体筛选步骤。

## 多个文库或已有结果

同一文库有多个 lane、同一供者需要联合分相、10x 同时有抗体或已有定量目录时，使用[多库清单](examples/config.json)或[新格元清单](examples/singleron.json)。下列命令从技能目录执行。`plan` 只解析示例，不读取 FASTQ。

```bash
python3 scripts/sc.py plan --config examples/config.json
python3 scripts/sc.py plan --config examples/singleron.json
python3 scripts/selftest.py
```

三平台示例中，T01 的两个 lane 属于同一文库，T01 和 T02 来自同一供者。

| 供者 | 文库 | 定量 | 分相与推断 |
| --- | --- | --- | --- |
| D01 | T01、T02 | 10x，T01 的两个 lane 合并计数 | 1 次联合分相，2 份等位表，2 次独立推断 |
| D02 | B01 | BD WTA | 独立分相和推断 |
| D03 | S01 | 新格元 | 独立分相和推断 |

### 在 Linux 上按清单运行

按[准备说明](references/setup.md)把一份示例另存为 `/srv/sc/config.json`，删去多余文库，替换路径和读对数。未知读对数时先用 [measure](references/setup.md#填写配置) 统计。以下以 D01 为例，`run` 自动预检后开始执行，`verify` 重新读取交付物。

```bash
CFG=/srv/sc/config.json
python3 scripts/sc.py inventory --config "$CFG"
python3 scripts/sc.py run    --config "$CFG" --donor D01
python3 scripts/sc.py verify --config "$CFG" --donor D01
```

仅预检时用 `preflight`。仅运行某一步时加 `--stage count`、`--stage velocyto` 或 `--stage numbat`。省略 `--donor` 会按配置处理所有供者。两项下游都直接依赖定量，可以单独补跑。已有结果先看[旧数据接入](references/legacy.md)，切勿重复提交。

## 每个样本交付什么

```text
out/T01/
├── outs/           raw、filtered、BAM、BAI 和平台报告
├── velocyto/       一个 loom 和 validation.json
├── Numbat/         T01_allele_counts.tsv.gz 和分相验收记录
└── Numbat_CNV/     log.txt、validation.json 和实际推断结果

out/D01_Numbat_joint/       同一供者多库共用的分相目录
Program/                    样本表、工作目录、日志和状态
```

新格元单库示例采用 `out/Singleron/S01/`，四个子目录保持一致。检查结果时，对照[逐项验收标准](references/acceptance.md)。

## 验证范围

1.1.0 在原生 Linux 上用三份真实文库的配对读段子集实测。每个平台从一对 FASTQ 开始，使用服务器已配好的软件和参考。三份结果的原始和过滤矩阵都通过 36,601 个基因的逐行核对，loom 与等位计数都覆盖全部过滤细胞，22 条常染色体分相通过。

| 平台 | 本次子集的 Numbat 结果 |
| --- | --- |
| 10x Chromium | 伪批量筛选后无保留事件 · `NO_CNV_AFTER_PSEUDOBULK_FILTER` |
| BD Rhapsody WTA | 单细胞筛选后无保留事件 · `NO_CNV_AFTER_CELL_FILTER` |
| 新格元 GEXSCOPE V2 | 完成 CNV 推断 · `CNV_INFERRED` |

前两项记录的是筛选止点，不能据此判断完整文库不存在 CNV。测试使用子集，未重跑整份文库。

**首次安装另行实测**　隔离目录内安装了已授权的 Cell Ranger、BD 4.0、CeleScope 2.2.2、velocyto、Eagle 和 Numbat。用已有 2020-A 归档验证解压，生成重复区掩码，重新构建 BD 和新格元索引，三个平台均通过预检。测试服务器访问 SourceForge 超时，使用本地 hg38 AF5e4 文件。1000G 面板复用本地文件，另确认官方下载地址返回 ZIP，未重新下载整个面板。

方法来源　[La Manno 等，RNA velocity，Nature 2018](https://pubmed.ncbi.nlm.nih.gov/30089906/)　·　[Gao 等，Numbat，Nature Biotechnology 2023](https://pubmed.ncbi.nlm.nih.gov/36163550/)
