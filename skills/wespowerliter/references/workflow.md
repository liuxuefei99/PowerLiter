# 从项目设计到分析脚本

## 确认本次起点

| 已有材料 | 下一步 | 先核对 |
| --- | --- | --- |
| 新交付的 FASTQ | 运行样本核对工具 | 取样设计、文库、lane、缺失端、样本身份 |
| 对齐后的 BAM | 判断能否进入变异和拷贝数流程 | 参考序列、读组、比对和重复标记记录、索引、是否已 BQSR |
| VCF 或 MAF | 复核、注释或作图 | 参考版本、样本映射、过滤条件、可分析范围 |
| 分段表或 CCF 表 | 分样本作图或多点整合 | 坐标体系、数值单位、纯度和不确定度来源 |

### 生成脚本前

已有项目保留原目录和阶段名称。新项目以 `WES_ROOT` 为根，`raw/` 只读，`metadata/` 保存表格，`program/` 保存脚本。以项目实际采用的最新一组核对表为准。先展示本次输入、输出和未解决项。

| 配置 | 核对内容 |
| --- | --- |
| 样本关系 | 项目确认的 `WES_tumor_normal_pairs.tsv`、文库 ID、平台、批次和独立取样点 |
| 组装与靶区 | 默认方案为人类 GRCh38。FASTA、索引、序列字典、捕获 BED、已知位点、频率库和正常样本面板须匹配。核对 contig 名、长度和坐标约定 |
| 软件 | 在执行节点核对程序、依赖、索引及版本。只检查当前选定模块。已有环境优先，遗留工具隔离运行 |
| 计算资源 | 调度配额、可用 CPU 和内存、临时盘及输出盘空间、I/O 压力、最大并发数 |

缺路径时列出缺项及受影响步骤。未验证的脚本标明待配置，不提交。面板或频率库缺失时说明影响，确认分析条件后再进入相应步骤。不要把其他项目的批次、捕获试剂、人群参数或数据库版本带进来。

## 生成顺序

按需生成 `Rscript ... --root "$WES_ROOT"` 驱动的 R 脚本或沿用项目现有生成器。先读样本表和配对表，再按样本及肿瘤/对照组合分别写 Shell 脚本。生成器与提交入口分开。下表是**生成目标**，安装包不内置这些外部软件或已生成的任务。

| 阶段 | 脚本命名示例 | 交付与检查 |
| --- | --- | --- |
| 1 | `1.fastp.<sample>` | fastp 双端输出和 QC 统计。逐 lane 保留配对、读组信息和读数 |
| 2 | `2.ReadMap38.<sample>` | BWA 比对，Samtools 或 Sambamba 排序，标记重复，GATK BQSR，输出带索引的 `2.ReadMap_hg38/<sample>/<sample>_bqsr.bam` |
| 3 | `3.Mutect38.Mutect2.<tumor>`、`3.Mutect38.Strelka.<tumor>` | 肿瘤和匹配对照均通过检查后，两个调用器独立运行，分别保存结果 |
| 4、5、14 | `Annovar38`、`VEP38`、`HLA38`、`pVACseq38` | 注释和免疫分支。HLA 分型可从匹配对照的清洗读段开始 |
| 15–18 | `Freec38`、`CNVkit38`、`FACETS38`、`PureCN38` | 以匹配 BAM 和各自资源为入口，不依赖新抗原预测完成 |
| 19–21 | `ToMaf38`、`SampleAnalysis38`、`MesKit38` | 队列与病例 MAF、单图和底表。多点演化单独判断 |

同一样本不同 lane 使用不同 `ID`，`SM` 与样本表一致，`LB` 反映真实文库。多 lane 可分别比对后按样本合并，保留读组。默认标记重复并保留读段。BQSR 使用一致的已知位点，先 BaseRecalibrator 再 ApplyBQSR。不要对已完成校正的 BAM 重复执行。文件检查还应覆盖可读性、读组、覆盖度、污染和同一病例身份一致性。

### 将配对表转换为任务

用项目已批准的核对目录作为 `CHECK_DIR`。R 读取各列时保留前导零，禁用因子转换和列名改写。下面的代码只构造任务清单，不提交任务。

```r
read_check <- function(name) {
  folder <- Sys.getenv("CHECK_DIR")
  stopifnot(nzchar(folder), dir.exists(folder))
  read.delim(file.path(folder, paste0("WES_", name, ".tsv")),
             colClasses = "character", check.names = FALSE, na.strings = NULL,
             quote = "", comment.char = "", stringsAsFactors = FALSE)
}
sheet <- read_check("sample_sheet")
pairs <- read_check("tumor_normal_pairs")
stopifnot(nrow(pairs) > 0L, !anyDuplicated(sheet$sample_id),
          !anyDuplicated(pairs$tumor_sample))
tumor <- match(pairs$tumor_sample, sheet$sample_id)
normal <- match(pairs$normal_sample, sheet$sample_id)
stopifnot(!anyNA(c(tumor, normal)),
          all(sheet$patient_id[tumor] == pairs$patient_id),
          all(sheet$patient_id[normal] == pairs$patient_id),
          all(sheet$sample_role[tumor] == "tumor"),
          all(sheet$sample_role[normal] == "normal"),
          all(sheet$has_complete_pair[c(tumor, normal)] == "TRUE"),
          all(sheet$issues[c(tumor, normal)] == ""))
jobs <- rbind(transform(pairs, caller = "Mutect2"),
              transform(pairs, caller = "Strelka"))
```

示例的 3 组配对得到 6 个调用任务。对照样本的清洗、比对和校正只做一次。在 R 生成器中按 `jobs` 的每行分别写脚本，使用 `shQuote(..., type = "sh")` 处理 Linux 路径和参数，不执行表格中的文本。汇总入口分别为 `Mutect38.Mutect2.sh` 和 `Mutect38.Strelka.sh`。两批都结束后才比较结果。

## 执行与恢复

- 每个样本的 fastp 通过后可独立开始比对。两端 BAM 通过后再调度该配对的调用器。按输入依赖调度，编号只用于定位。VarScan 不在默认方案内。
- 每条 Shell 脚本使用严格错误处理、路径引号及明确的模块日志。写入项目限定的新目录。提交前检查 Shell 语法和展开后的输入路径。
- 并发上限取调度器配额、可用核数除以单任务线程数、可用内存除以单任务峰值和磁盘负载所允许任务数的最小整数。计入所有并行分支和管道。共享盘上 Manta、pileup、覆盖度计算先小批试跑。
- 为每个阶段和样本建立独占锁。续跑先查任务状态及输出格式、索引和完成记录。空文件、断掉的管道或无配套索引都不能标为完成。保留失败目录，只重跑受影响的部分。不要按进程名批量调整或终止任务。
- 记录结果相关的软件版本、参考、阈值和输入来源。报告失败阶段、受影响样本、可复用结果及最短恢复步骤。
