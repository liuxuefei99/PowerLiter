---
name: scpowerliter
description: 处理人源单细胞或单核 RNA 测序的配对 FASTQ。根据建库记录区分 10x Cell Ranger、BD Rhapsody WTA 和新格元 GEXSCOPE，准备 GRCh38 参考和软件，检查定量结果，运行 velocyto、Numbat 分相与逐库 CNV 推断。用于新样本配置、Linux 预检、分步运行和交付复核。
---

# SCpowerLiter

处理 Linux 上人源 10x、BD WTA 和新格元 RNA 文库。三个平台的定量矩阵统一为 GRCh38-2020-A 的 36,601 行基因，ID、名称和顺序一致。记录各自的 STAR 版本，版本不同不影响验收，遇到实际索引不兼容时再重建。按用户指定的范围执行，区分新跑、复用、预检和抽样验证。未经授权不上传样本、创建监控、修改既有数据或重复派发任务。

## 接到新样本

1. 明确 Linux 服务器上的项目根、物种、参考版本、平台、试剂盒、是否单核、是否混样、每个物理文库对应的供者和读对清单。缺关键映射先核实。只接受人 GRCh38-2020-A 常规单供者表达文库。未拆分多供者、其他物种、空间、VDJ、ATAC、固定探针、靶向、未适配试剂盒须单独设计。
2. 仅在原生 Linux 服务器上获取和处理测序数据及参考。禁止 Windows、WSL、Windows 代理或中转接收原始组学文件。Windows 只读文档、脱敏配置或运行 `plan`。不把样本标识、条码、变异或私有路径发给外部服务。服务器失败时留在 Linux 侧排查。
3. 查 [配置示例](examples/config.json) 和 [环境与参考](references/setup.md)。原始读段留在 `raw/` 和 `SCP/`。逐库填 `id`、`donor`、`platform`，保留原始 `source_label` 与核定的 `tissue`。LLN、LALN 等按原值保留。不要从样本名猜供者。同一文库的多个 lane 合在 `pairs`，独立建库各占一行。单个库的多个技术文件不能冒充不同供者。
4. 对照 `raw/`、`SCP/`、`raw_Singleron/`、`out/` 和 `out_Singleron/`，列全已验收、缺步骤、尚未启动、运行中、命名存疑和失败文库。项目若使用 `program/`，先查原清单和日志。按[历史结果接入](references/legacy.md)确认别名、供者与标签。没有完全同名的目录不足以断定要重跑。
5. 脚本路径相对于本技能目录。配置及临时文件留在项目数据盘，避免占用 home。核对磁盘余量、可用内存、线程、运行中的进程及调度队列，尤其防止同一 BAM 被多个 velocyto 任务排序。共享机任务默认控制在线程和内存总量各三分之二以内，服从更低的队列限额。列清缺失软件、版本、获取途径与实际路径。未经授权不要安装或下载。

## 按平台做定量

- **10x** 见 [Cell Ranger](references/setup.md#10x)。核实 3′ v2/v3/v4，R1 是条码和 UMI，R2 是插入序列。检查 `SCP/<id>_CSP`。只有确证同一份细胞、对应抗体文库和真实面板才加入 `adt`。仅凭 CTC 标签不能判断。
- **BD** 见 [BD Rhapsody](references/bd.md)。仅 4.0 单库 WTA。保持原文件名，保留原生 RSEC 和 R2 BAM。数字 CB 按字符串，UB 来源为 MA。核对原生与转换后的细胞、分子和标签。
- **新格元** 见 [CeleScope](references/singleron.md) 和 [GEXSCOPE V2 配置](examples/singleron.json)。V2 已验证的组合为 CeleScope 2.2.2、STAR 2.7.11a、`scopeV3.0.1` 和 `GeneFull_Ex50pAS`。按实际试剂盒准备专用索引。已有原生输出可用 `native_outs` 接入。完整保留三段式条码，按库核对校正标签和原始标签，禁止按 10x 截前 16 位。
- 三者统一核对原始和过滤 MEX、36,601 个 GEX ID、读对数、报告、BAM 与 BAI。非 10x 不伪造 H5、molecule_info 或厂商报告。若项目有经核实的特定细胞白名单，保留原始矩阵，本版默认全 filtered，不能偷偷缩减或忽略指定子集。

## 执行和验收

从 [使用指南](README.md) 选择 `scripts/sc.py` 的 `plan`、`measure`、`preflight`、`run` 或 `verify`。未指定运行范围时用 `plan`。正式运行按供者选择，首轮每平台先看一位供者。`run` 内置预检。有完整定量结果时按需分步执行，不要重跑定量。遇到失败核对 `Program/logs` 和 `Program/status`，保留现场。

1. `count` 完成并验收后才可进入两个下游步骤。检查 `Program/samples.tsv`、`Program/status/count_<id>.json` 及 `out/<id>/outs/`。新格元专用批次可设 `"layout": "Singleron"`，使用 `out/Singleron/<id>/`。缺少 36,601 行基因模板时先按[参考说明](references/setup.md#第一次生成基因模板)运行 `gex_template.py`。
2. `velocyto` 使用原始 GTF 与 hg38 重复区掩码。验收唯一 loom、三层、细胞 ID 和基因 ID。给出 filtered 与 loom 的数量差。这个步骤提供剪接计数，不能据此宣称已推断轨迹或速度方向。
3. [Numbat](references/numbat.md) 读取定量 BAM、条码和原始整数 UMI，独立于 loom。逐库计数、按人联合分相、逐库推断。确认 hg38、1–22 号染色体、AF5e4、ref_hca、seed 1234。默认 CB/UB。复现旧批次时依据清单和 BAM 明确指定 10x CB/Auto 或新格元 CR/UR。无可信事件或克隆时按日志给出具体止点，禁止编造克隆树或断言生物学阴性。

逐库按 [验收表](references/acceptance.md) 报告四个目录、样本与读对、细胞数、loom 覆盖、分相覆盖、CNV 终态、缺件和实际运行环境。不能把参考索引存在、脚本退出码为零、预检通过或模拟结果单独作为真实验收依据。
