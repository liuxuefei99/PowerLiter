# 体细胞变异与注释

## 从同一组肿瘤和对照开始

1. 核对两个 BAM 的读组样本名、索引、组装和取样关系。两种方法使用相同配对、参考及可比较区域。保留各自的原始结果和过滤记录。
2. [Mutect2](https://gatk.broadinstitute.org/hc/en-us/articles/360040097852-Mutect2) 指定匹配对照的实际样本名，核对正常样本面板和人群频率资源。保留调用统计。按项目设计加入污染估计或方向偏倚模型，经 FilterMutectCalls 后另导出 PASS。
3. [Strelka2](https://pubmed.ncbi.nlm.nih.gov/30013048/) 使用体细胞模式与对应的外显子组设置。若用 Manta 提供候选 indel，先核对同一配对及候选文件。将 somatic SNV 和 indel 两类结果分别检查、筛选及规范化。
4. 对每个样本保留两个工具的有效分析区域、原始记录数、PASS 数和导出数。某一方没有 PASS 结果时先确认任务是否完成，不能直接把缺表算作零突变。

## 比较两张 PASS 表

在同一参考上拆分多等位记录、左对齐并裁去多余碱基。可用 [bcftools norm](https://samtools.github.io/bcftools/bcftools-man.html#norm) 对每份 VCF 单独处理。以下写法要求已设置参考和输入文件，结果路径必须是新文件。

```sh
set -euo pipefail
umask 077
: "${REF_FASTA:?}" "${INPUT_VCF:?}" "${NEW_VCF:?}"
test ! -e "$NEW_VCF" && test ! -L "$NEW_VCF" || exit 1
bcftools view -f PASS -Ou "$INPUT_VCF" |
  bcftools norm -f "$REF_FASTA" -c e -m -any -Oz -o "$NEW_VCF"
```

上面的命令只按记录筛选。多等位位点还要在原始 VCF 中逐个核对 ALT、肿瘤样本的等位证据及调用器的过滤标记。Mutect2 若提供 `AS_FilterStatus`，按该版本的头部定义和原始 ALT 顺序解读，结合可用的 GT、AD 核对。不能把整行 PASS 直接赋给拆分后的每个 ALT。存疑的等位基因单列待核。

将已核对的**肿瘤样本 ID** 加到每条记录。列顺序依照 [Mutect2 示例](../examples/mutect2.tsv) 和 [Strelka 示例](../examples/strelka.tsv)。`POS` 从 1 开始。`FILTER` 必须是 `PASS`。工具仅处理主染色体 1–22、X、Y 的 SNV 和简单锚定插入缺失。复杂替换和结构变异单独保留。

```sh
python scripts/caller_support.py --mutect2 examples/mutect2.tsv --strelka examples/strelka.tsv --out support.tsv
```

输出按 `sample_id + assembly + CHROM + POS + REF + ALT` 对照。`Mutect2;Strelka` 表示两者报告了同一变异。其余行保留单工具来源，以便复核覆盖、等位基因深度和过滤记录。支持数本身不构成生物学验证。

**与旧流程的区别**　旧表只按染色体和位置求交集。同一坐标可能有多个 ALT，公开版按完整变异键匹配。复核历史结果时保留原表和差异计数，不直接替换已发表结果。

输入表为空、样本集合不同、版本标记或染色体前缀不一致、同一样本重复记录时，脚本退出 2。它不读取参考序列，无法替代上游的 REF 校验或左对齐。示例坐标仅用于演示表格逻辑。

## 注释与 MAF

| 目录 | 保留内容 |
| --- | --- |
| `3.Mutect38/` | 每例的 Mutect2 过滤结果、两个 PASS 表和 `<tumor>.caller_support.tsv` |
| `3.1.Strelka/` | 每例原始 SNV、indel VCF、索引与运行记录 |
| `4.Annovar38/` | 分开保存 Mutect2 PASS 与双工具支持集的注释表，记录组装、转录本策略、注释库版本及授权 |
| `19.Maf38/` | 队列 `All.Patient.Maf` 和每例 `<patient_id>.Maf`，附转换前后计数和剔除原因 |

默认按双工具支持集汇总，同时保留所有单工具记录。需要该集合的 VCF 时按完整变异键回连已规范化的记录，保留样本和基因型字段。不能把简化 TSV 当成完整 VCF。

使用项目已验证的 MAF 转换器，检查肿瘤条码、正常样本映射、参考组装、变异分类、基因与转录本、REF/ALT 和深度。核对不同转录本造成的重复。计算 TMB 时先确认变异筛选规则及每例实际可检测的 Mb 分母。
