[科研知识库](https://github.com/liuxuefei99/knowledge-base)　/　01 文献管理

# PubPowerLiter

**拿到论文 PDF 之后，还缺什么？**

论文正文可能把附表列为单独文件，把代码放在 GitHub，把数据存入受控数据库。PubPowerLiter 帮助 AI 助手按篇归档，让你能分清哪些材料已保存、哪些只有链接、哪些还需要核对。

[下载技能包](https://github.com/liuxuefei99/knowledge-base/releases/download/pubpowerliter-2026.12.15/pubpowerliter.zip)　·　[示例指令](#示例指令)　·　[离线示例](#离线示例)　·　[归档清单](#归档清单)　·　[脚本](scripts/pubpowerliter.py)

## 从一篇神经母细胞瘤论文开始

我们在这篇论文中研究了神经母细胞瘤细胞如何通过 TAC1–TACR1 信号影响血管内皮细胞，并推动肿瘤转移。以它为例，看看一篇论文从检索到归档需要核对哪些信息。

**Liu X, Wang Y, Cheng Y, et al.** [The paracrine TAC1-TACR1 signaling promotes endothelial senescence and metastatic progression in neuroblastoma](https://doi.org/10.1016/j.canlet.2026.218506). *Cancer Letters*. 2026, 650, 218506.

| 核对项 | 这篇论文的线索 | 可以确认什么 |
| --- | --- | --- |
| 书目 | [PMID 41985871](https://pubmed.ncbi.nlm.nih.gov/41985871/) | 用题名和 DOI 核对论文身份 |
| 全文 | [ScienceDirect 文章页](https://www.sciencedirect.com/science/article/pii/S0304383526002697) | 核实可访问版本和本地 PDF |
| 附件 | 正文引用与期刊附件清单 | 逐项核对图号、补图与附表 |
| 代码 | 期刊页的 *Code availability* | 额外分析信息可按合理请求向作者索取 |

**“可向作者索取”该怎么记？** 在来源栏记下期刊声明。尚未确认独立代码包是否存在时，将代码标为“待核”。如果已确认某个文件存在、需要作者授权才能取得，再记为“访问受阻”。只有实际收到文件并核对后，才标为“已收齐”。

## 示例指令

解压后，先阅读 [SKILL.md](SKILL.md)。将完整的 `pubpowerliter/` 文件夹放入客户端的技能目录，保留 `scripts/`、`references/` 和 `agents/` 的相对位置。能识别该技能后，可以直接使用这段指令。

> 使用 $pubpowerliter 整理神经母细胞瘤论文 PMID 41985871，在当前项目的 papers 目录建档。先核对题名与 DOI，再分别列出全文版本、正文图、补图和附表。只获取允许保存的公开文件，数据集只记录登录号和访问条件。按原文记录代码获取方式，不代发邮件。逐项列出已保存文件、未核实项目和原因。

**助手负责**核对论文身份、访问权限、版本和出版方的附件清单。**脚本负责**整理书目、建档、入库和本地文件检查。Excel 批次由助手逐行处理。只想整理现有文件时，可以直接运行下面的离线示例。

## 离线示例

**Python 3.10 或更高版本** · 无需登录 · 无需联网 · 演示只用标准库

进入解压后的 `pubpowerliter/` 目录运行。输入包括[真实公开书目](examples/paper.json)和[模拟附表](examples/demo.csv)。附表只演示文件分类，不含论文原始数据，也不属于原论文的补充材料。

```sh
python scripts/pubpowerliter.py self-test
python scripts/pubpowerliter.py prepare --metadata examples/paper.json --root demo-output --label NB-TAC1
python scripts/pubpowerliter.py ingest --folder "demo-output/Cancer Lett_2026_NB-TAC1" --category table --source examples/demo.csv
python scripts/pubpowerliter.py audit --folder "demo-output/Cancer Lett_2026_NB-TAC1"
```

第一条命令应输出 `self-test OK`。其余三条命令依次建档、复制附表、检查本地文件。运行后打开 `demo-output/`。

```text
Cancer Lett_2026_NB-TAC1/
├── 文献元数据.json
├── README_来源与缺口.txt
├── 附表_demo.csv
├── 下载日志.jsonl
└── 归档审计.json
```

打开 `归档审计.json`，查看这四个字段。

| 字段 | 首次运行结果 | 如何判断 |
| --- | --- | --- |
| `payload_files` | `1` | 只有模拟附表，元数据和日志不计入 |
| `categories.table` | `1` | 识别到一份附表 |
| `has_fulltext` | `false` | 没有符合命名和文件检查要求的全文 PDF |
| `open_gaps` | `["fulltext not acquired"]` | 下一步应核对并补齐全文 |

**再试一次**　重复执行最后两条命令。相同内容的附表会返回 `duplicate`，文件数仍为 1。整理真实论文时，使用单独的归档目录，避免混入演示文件。

## 归档清单

将期刊列出的每个项目写入 `README_来源与缺口.txt`。建议每行保留“项目、来源、版本、状态、文件名或原因”。同一篇论文的正文、附表和代码可能处于不同状态。

| 状态 | 何时使用 |
| --- | --- |
| ✅ 已收齐 `acquired` | 该项文件已保存，且内容与来源核对一致 |
| ➖ 未单独提供 `not_published` | 期刊或作者明确说明没有单独文件 |
| 🔗 外部存放 `external_accession` | 已记录数据库登录号和访问条件 |
| 🔒 访问受阻 `blocked` | 已知有文件，尚需登录、验证或取得权限 |
| ⬜ 待补 `missing` | 原文明确提及，已按允许的途径查找，仍未取得 |
| 🔎 待核 `unknown` | 还没有对照原文或期刊清单确认 |

> `audit` 仅自动提示全文缺口。即使 `open_gaps` 为空，仍要逐项核实图表、附件和代码。题名、DOI、图注和页末内容也需要人工或助手核对。

<details>
<summary><strong>检查真实文献前的准备</strong></summary>

- **浏览器**　按[连接说明](references/browser-access.md)实测 Chrome 或 Edge。联网命令中的 `--browser-checked` 只记录已完成的检查。机构登录始终在官方页面完成。
- **文件传输**　先确认来源、类别、包内清单和准确字节数。Windows 不接收或中转任何原始组学数据。普通文件每个不超过 200,000,000 字节，大小未知不下载。原始组学数据仅由获授权的 Linux 服务器直连来源。
- **PDF 检查**　可选安装 `pypdf` 检查页数与加密状态。未安装时脚本只检查 PDF 文件头和结束标记。仅有预印本时仍须跟进正式全文。
- **已有材料**　先看缺口记录，复用合格文件。默认复制入库，避免移动原件。不同书目碰到同名目录时，可换用更具体的 `--label`。

完整规则见 [SKILL.md](SKILL.md) 和[来源核对指南](references/source-routing.md)。

</details>
