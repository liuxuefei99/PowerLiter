# SCpowerLiter

**10x · BD Rhapsody · 新格元**

从配对 FASTQ 到 **36,601 行基因表达矩阵、loom 和 Numbat CNV 结果**。已有定量结果时，可以只补下游。同一供者的多个文库共用一次分相，分别推断 CNV。

[三平台配置](examples/config.json)　·　[新格元单库示例](examples/singleron.json)　·　[软件和参考](references/setup.md)　·　[样本交付](references/acceptance.md)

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

## 第一次使用

给已安装技能的助手一条指令。将路径换成实际的 Linux 项目目录。

```text
使用 $scpowerliter 处理 Linux 服务器 /srv/sc/raw_Singleron/S01 下的配对 FASTQ。
这是供者 D01 的新格元 GEXSCOPE V2 文库。先检查软件和参考，缺什么列出安装方法与路径。
准备好后按 GRCh38-2020-A 定量，交付 36,601 行基因矩阵、loom 和 Numbat 结果。
已有合格结果直接复用。最后把每个步骤的状态和输出路径列出来。
```

命令行也可以从本目录直接开始。示例只含虚构路径和数量。`plan` 只解析配置，不读取 FASTQ，也不检测服务器环境。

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

## 在 Linux 上运行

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

三个平台各用一万对真实读段通过 Linux 预检，并复核了已有完整文库的定量结果。10x 与 BD 复核了已交付的 loom、分相和 CNV 结果。新格元 V2 从同一文库选取 192 个细胞，完成 loom、22 条常染色体分相、CNV 推断和结果复核。三份完整文库均未从 FASTQ 重新计算。

方法来源　[La Manno 等，RNA velocity，Nature 2018](https://pubmed.ncbi.nlm.nih.gov/30089906/)　·　[Gao 等，Numbat，Nature Biotechnology 2023](https://pubmed.ncbi.nlm.nih.gov/36163550/)
