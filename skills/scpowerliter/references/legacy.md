# 已有样本怎么接着做

## 先核对目录

核对 `raw/`、`SCP/`、`raw_Singleron/`、`out/` 和 `out_Singleron/`。按原始样本表、历史命令和输出报告确认别名。不得因短横线、下划线或拼写差异自动合并样本，或把已有结果当作新文库重复计数。`inventory` 只读取配置里列出的库，列出目录和本版验收记录是否存在。它不会把一个已有的目录判定为分析成功。

对于已有完整 `out/<id>/outs` 的文库，先检查旧记录和来源。`adopt` 对已交付的标准结果做定量验收并在 `Program/status/` 新增记录，保留原始样本和已有历史记录。已有 10x 要保留 `molecule_info.h5`、两套 MEX 和 H5、报告、BAM 与 BAI，已知真实读对数和化学版本。给 velocyto 的原样本目录还须保留运行完成的 `_log`。

```bash
CFG=/srv/sc/config.json
python3 scripts/sc.py inventory --config "$CFG"
python3 scripts/sc.py adopt --stage count --config "$CFG" --donor D01
python3 scripts/sc.py verify --stage count --config "$CFG" --donor D01
```

只有核实某一步确实缺失并获准补跑时，才执行对应命令。同一位供者应始终包含全部文库。历史 CNV、分相或 loom 文件缺少本版记录时按原流程复核，不能套用新成功标记或覆盖原目录。

```bash
python3 scripts/sc.py run --stage velocyto --config "$CFG" --donor D01
python3 scripts/sc.py run --stage numbat   --config "$CFG" --donor D01
```

## 新格元旧目录

旧版 CeleScope 常见 `out_Singleron/<id>/outs/filtered/barcodes.tsv.gz` 和 `<id>_Aligned.sortedByCoord.out.bam`。在新项目根的完整配置中将对应样本改为下列格式，保留原始目录。`native_outs` 与 `pairs` 二选一。`--stage count` 在此模式调用[原生输出接入](singleron.md)，核对矩阵和标签、补新交付目录的索引，跳过重新建库和定量。

```json
{
  "id": "S01",
  "donor": "D03",
  "platform": "singleron",
  "native_outs": "/srv/previous/out_Singleron/S01/outs",
  "numbat_tags": "CR/UR"
}
```

1. 查原先的 `samples.tsv`、命令和 BAM 标签。`CR/UR` 仅用于确实采用这组标签、能与过滤条码对应的历史批次。若历史 10x 使用 `CB/Auto` 也须显式声明。新项目默认 `CB/UB`，BD 只接受 `CB/UB`。
2. 原始 CR/UR 与校正后的 CB/UB 可能不同。保留校正值，不在源 BAM 内改标签。velocyto 另外核验 CB/UB。只有 CR/UR 支持的样本可以单独核查 Numbat，不能将缺失的校正标签当成已验证。
3. 缺少试剂盒、原始读对数或报告时据实记录。旧结果可用于核对下游，不能作为这版 FASTQ 到定量步骤通过的证据。

## 旧 loom 的三段式条码

保留三段条码。先核实每段长度、条码顺序、样本前缀和后缀。以下仅演示三个 9 bp 片段、顺序一致、前缀为 `S01:`、后缀为 `x` 的情况。不要把示例直接套到其他试剂盒。

```bash
python3 scripts/compare_loom.py \
  --barcodes /srv/previous/out_Singleron/S01/outs/filtered/barcodes.tsv.gz \
  --loom /srv/previous/out_Singleron/S01/velocyto/S01.loom \
  --widths 9 9 9 --order 123 --prefix 'S01:' --suffix x
```

`--order 312` 表示按 loom 第 3、1、2 段重排后与 count 的第 1、2、3 段比较。只有原始建库记录或明确验证支持时才改变顺序。有需要时用 `--indices /srv/sc/Program/S01.matched.tsv` 输出按 count 顺序排列的交集列号，从 1 开始。旧 loom 可能包含未过滤细胞，分别报告 `count`、`loom`、`matched`、`count_only` 和 `loom_only`。完全匹配退出 0，部分匹配退出 2，空交集或条码冲突则报错。不得截断成 16 位、丢掉任意一段或用全零列代替缺失细胞。
