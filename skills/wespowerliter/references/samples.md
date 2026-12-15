# 样本核对

## 两张输入表

[设计表](../examples/design.tsv) 每个样本一行，使用 UTF-8、制表符分列。保留表头。原始路径和患者标识只在授权项目中使用。

| 字段 | 规则 |
| --- | --- |
| `patient_id` | 同一病例所有取样点和对照共用一个编码 |
| `sample_id` | 全表唯一，和 `raw/` 下的一级目录名一致 |
| `sample_role` | `tumor` 或 `normal`，由项目设计确认 |
| `tumor_site` | 肿瘤填独立取样点标识。用 `region_1`、`region_2` 或 `primary_day0`、`relapse_day90` 区分。对照可填 `-` |

标识用字母、数字或下划线开头，后面可含点和连字符。一个部位重复建库时先核实样本关系，同一病例重复使用同一取样点标签会被标记。未确定独立性的技术重复不可人为分配新标签。

[文件清单](../examples/paths.tsv) 只有 `path` 一列。每行是 `raw/样本目录/文件名`，使用正斜杠。脚本只读取普通 TSV，不接受符号链接。以下两种入口任选一种。

```sh
python scripts/wes_manifest.py --design examples/design.tsv --manifest examples/paths.tsv --out preview
```

在 Linux 上直接检查项目目录时，把 `WES_ROOT` 设为已确认的项目路径。此命令只列目录和读取文件元信息，拒绝链接、嵌套目录和写入 `raw/`。

```sh
: "${WES_ROOT:?请设置项目根目录}"
python scripts/wes_manifest.py --design "$WES_ROOT/design.tsv" --root "$WES_ROOT" --out "$WES_ROOT/metadata/check-01"
```

## 怎样配对

| 同一目录下的文件 | 判定 |
| --- | --- |
| `region_2_1.fq.gz` 和 `region_2_2.fq.gz` | 最后一个读端标记决定 R1/R2。取样点编号 2 保留 |
| `T_L001_R1_001.fastq.gz` 和 `T_L002_R2_001.fastq.gz` | 两个 lane 各缺一端，即使 R1 和 R2 总数相同 |
| 两个 lane 各有完整 R1/R2 | 一个样本、两对文件。处理时保留 lane 和读组 |
| 只有一个完整肿瘤样本和一个完整对照 | 可列出配对，不进入多点演化分析 |

文件名只有读端数字可不同，其他部分包括 lane、分片和扩展名都要吻合。核对所有前缀是否都属于该样本。脚本无法从文件名识别错放的完整文件对，也无法通过清单确认文件字节数、压缩完整性或样本身份。

## 按这个顺序检查输出

| 表 | 先看哪一列 |
| --- | --- |
| `WES_fastq_manifest.tsv` | `issues` 定位未配对的源文件 |
| `WES_sample_sheet.tsv` | `has_complete_pair` 与 `issues`。未登记样本不能自动参与配对 |
| `WES_tumor_normal_pairs.tsv` | 每行的肿瘤和对照必须来自同一病例。一个对照可以对应多个取样点 |
| `WES_evolution_eligibility.tsv` | 比较 `planned_tumor_points` 与 `complete_tumor_points`，检查 `evolution_eligible` 和 `issues` |
| `WES_fastq_rename_plan.tsv` | 只给单对文件建议链接名。多 lane 不能合并到同一目标名 |

`sequencing_design` 按**已配齐的独立取样点**计为 `no_tumor`、`single_point` 或 `multi_point`。计划三点、只到两点时仍会显示 `multi_point`，但资格为 `FALSE`。`tumor_sample_count` 和 `normal_sample_count` 记录完整样本数。样本表中出现问题时，不能只看资格表。

## 发现问题时

- **退出 0** 表示文件名和设计核对通过。单点样本也能通过。
- **退出 1** 表示已写出五张表。`missing_R1` 或 `missing_R2` 先核对分片和上传状态。`no_fastq` 对照目录与设计表。`duplicate_tumor_site`、`multiple_normals` 或 `unregistered_sample` 回查设计，不能自动选择。
- **退出 2** 表示参数、输入格式或读写异常。不要使用可能残留的部分报告，修复后选择新目录。

原始文件保持不动。确实需要标准化时，先核对计划表中的来源、目标和冲突，再按授权在 `clean_fastq_links/` 建链接。原始文件直接改名需要单独确认。
