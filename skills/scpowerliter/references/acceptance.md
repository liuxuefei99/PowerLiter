# 按文库验收

## 先确定这一轮要验收什么

优先选有历史记录、能核对输入和结果的代表性文库。在项目数据盘用新的验收目录，保护已交付结果。分别记录从 FASTQ 新跑、复用已有结果、抽样验证和仅预检的范围。下文路径以默认布局为例。专用新格元批次设置 `"layout": "Singleron"` 后，将 `out/` 换成 `out/Singleron/`。

| 要覆盖的情况 | 对照内容 |
| --- | --- |
| 10x 常规与多 lane | 同一库的不同 lane 不漏、不重。核对 Chemistry、读对数、细胞数、原始 UMI、基因和条码集合 |
| 10x 配对抗体 | 只配同一物理文库，全量抗体 ID、GEX 与抗体读数分别核实。下游只取 GEX |
| BD WTA | 自带演示通过后再验收真实文库。对照原生 RSEC、R2 比对、数字细胞索引和校正 UMI |
| 新格元 | 各核实一份旧 `out_Singleron` 和新 FASTQ 定量。三段式条码完整保留。核对实际使用的 CB/UB 或 CR/UR |
| 同一供者多库 | 一个联合分相目录，库数等于等位表数和独立 CNV 判定数。不同供者不得合并 |
| 无可信事件的文库 | 依实际日志、返回值和中间表确认筛选止点，不要求一定有克隆树 |

## 逐项检查

**1　`out/<id>/outs/`**

- `raw_feature_bc_matrix/` 和 `filtered_feature_bc_matrix/` 均有 `matrix.mtx.gz`、`features.tsv.gz`、`barcodes.tsv.gz`。坐标合法，非零项是正整数，维度与实际行列和条目数相符。两套矩阵 feature 顺序相同，36,601 个 GEX ID 与 2020-A GTF 相同。filtered 条码唯一且属于 raw。
- `possorted_genome_bam.bam` 和 `.bam.bai` 通过 quickcheck 和索引读取。头部为坐标排序，常染色体命名与长度符合参考。核对每个过滤条码的标签，不能用 BAM 存在代替可用性。
- 10x 还需两份对应的 `.h5`、`molecule_info.h5`、`metrics_summary.csv`、`web_summary.html`。检查 CB/UMI 长度、报告读对数、细胞数与矩阵对应关系。
- BD 还需 `bd_matrix_validation.json`、`validation.json`、厂商 CSV 与 HTML。保留 `out/<id>/bd_native/`。BD raw 按厂商未过滤表的读数门槛定义，与 10x raw 的含义不同。
- 新格元保留原生 BAM、矩阵、报告和可用的 STARsolo 汇总，检查 `validation.json`。历史缺少读数时为 `null`，须标明验收范围。
- 主流程在 `Program/status/count_<id>.json` 记下清单、验收数据以及关键输入的大小和修改时间。更换文库或重建 BAM 后不能沿用旧下游记录。

**2　`out/<id>/velocyto/`**

- 目录内有且只有一份非空 loom，`matrix` 与 `spliced`、`unspliced`、`ambiguous` 同形，逐块验证三层有计数且总和等于主矩阵。CellID 和基因 ID 唯一，报告细胞总数、未匹配与零计数细胞。
- 10x 使用 `run10x`，单 GEM 的 `<id>:<barcode>x` 对应 `<barcode>-1`。允许为过滤集合的子集，记录缺失。BD 使用数字字符串。新格元使用完整三段条码，若需移除段间分隔符，只在临时投影中处理，提供 `cell_ids.tsv` 对照，不能有碰撞。BD 和新生成的新格元 loom 必须覆盖全部过滤细胞。旧 loom 单独做[集合比较](legacy.md#旧-loom-的三段式条码)。
- 非 10x 选择带校正 UMI 的唯一主比对。计数启用 uint32。临时排序 BAM 隔离在本次工作目录，不复用以前的排序中间文件。

**3　`out/<id>/Numbat/` 和 `out/<id>/Numbat_CNV/`**

- 见[详细判读](numbat.md#查看结果)。每位供者核对 22 份目标 VCF、22 份 TBI、22 份分相 VCF。还有每库的 `<id>_allele_counts.tsv.gz` 和验证记录。查供者、GT、深度、白名单和缺少遗传距离的记录。
- 只做完等位计数与分相时写“前处理完成”。完整判定以 `Numbat_CNV/validation.json`、`log.txt` 和本轮产物为准。有克隆时检查分段、联合后验、克隆后验、树及图。无可信事件时保留明确筛选阶段的证据。
- `COMPLETED` 表示该作业的检查已通过。生物学结果看 `outcome`，不能从作业状态推断 CNV 阴阳性。不能用别的样本的树或旧结果补文件。

## Linux 复核

```bash
python3 scripts/sc.py verify --config /srv/sc/config.json --donor D01
```

主流程的 `Program/logs/` 与 `Program/status/` 记录每库定量、每库 velocyto、每供者 Numbat 的状态。失败后检查相应日志以及 Numbat 自身的 `pileup.log`、`phasing.log`、`log.txt`。遇到活动任务、旧版输出或未验收的半成品，先核实进程和现有文件。未经明确授权不得删除、覆盖或重新派发。大型文库若触发 R 聚类规模限制，保留已验收的分相结果，另行确认推断策略，不能静默抽细胞。

回报时每库一行，写明供者代号、平台、读对、GEX/ADT 行数、filtered、loom 匹配与缺失、分相染色体数、等位覆盖细胞、CNV 判定及输出位置。研究项目的原文件、样本名和路径只在授权环境内使用。
