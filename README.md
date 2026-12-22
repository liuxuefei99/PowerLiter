# PowerLiter

## 技能目录

| Skill | 功能 | 下载 | 使用指南 |
| :--- | :--- | :---: | :--- |
| **[PubPowerLiter](skills/pubpowerliter/)** | 按 DOI、PMID 或文献清单归档全文、补图和附表，列出缺失文件 | [ZIP](https://github.com/liuxuefei99/PowerLiter/releases/download/pubpowerliter-2026.12.15/pubpowerliter.zip) | [论文归档](skills/pubpowerliter/README.md#示例指令) · [附表去重](skills/pubpowerliter/README.md#离线示例) |
| **[WESpowerLiter](skills/wespowerliter/)** | **肿瘤 WES**　从 FASTQ 到体细胞变异检测<br>**下游分析**　MSI、CNV/LOH、突变谱、HLA 分型、新抗原预测与多区域克隆演化 | [ZIP](https://github.com/liuxuefei99/PowerLiter/releases/download/wespowerliter-2026.12.15.1/wespowerliter.zip) | [分析流程](skills/wespowerliter/README.md#分析流程) · [下游分析](skills/wespowerliter/README.md#下游分析) |
| **[SCpowerLiter](skills/scpowerliter/)** | **一对 FASTQ + 平台名**　10x、BD WTA、新格元 V2 自动准备软件、参考和索引<br>**分析结果**　36,601 行表达矩阵、velocyto loom 和 Numbat CNV 推断 | [ZIP](https://github.com/liuxuefei99/PowerLiter/releases/download/scpowerliter-v1.1.0/scpowerliter.zip) | [单库示例](skills/scpowerliter/README.md#一对-fastq-怎么跑) · [三步分析](skills/scpowerliter/README.md#三步分析) · [样本交付](skills/scpowerliter/references/acceptance.md) |
| **[PicPowerLiter](skills/picpowerliter/)** | 上传一张照片，从 **24 种风格** 中任选几种，分别生成贴纸、插画、海报等独立图片 | [ZIP](https://github.com/liuxuefei99/PowerLiter/releases/download/picpowerliter-2026.12.15.1/picpowerliter.zip) | [第一条指令](skills/picpowerliter/README.md) · [选风格](skills/picpowerliter/examples/README.md) |

## 安装

### 从 ZIP 安装

解压所选 ZIP，将包含 `SKILL.md` 的整个文件夹复制到下表中的一个目录。

| 客户端 | 当前项目 | 所有项目 | 调用示例 |
| :--- | :--- | :--- | :--- |
| [Codex](https://developers.openai.com/codex/skills/) | `.agents/skills/` | `~/.agents/skills/` | `$pubpowerliter` · `$wespowerliter` · `$scpowerliter` · `$picpowerliter` |
| [Claude Code](https://code.claude.com/docs/en/skills) | `.claude/skills/` | `~/.claude/skills/` | `/pubpowerliter` · `/wespowerliter` · `/scpowerliter` · `/picpowerliter` |

PicPowerLiter 解压后可打开 `picpowerliter/examples/index.html`，对照样例选风格，复制指令。把指令和自己的照片一起发给已安装 Skill、支持原图编辑的客户端。

命令行示例需要 Python 3.10 或更高版本。文献检索见[机构访问说明](skills/pubpowerliter/references/browser-access.md)。测序数据留在 Linux 服务器上处理，分别参见 [WES 环境](skills/wespowerliter/references/quickstart.md) 和[单细胞软件与参考](skills/scpowerliter/references/setup.md)。

### 从本地仓库安装

在仓库根目录查看可用技能，按需选择一条安装命令。

```sh
python tools/skills.py list
python tools/skills.py install pubpowerliter --client codex
python tools/skills.py install wespowerliter --client codex
python tools/skills.py install scpowerliter --client codex
python tools/skills.py install picpowerliter --client codex
```

使用 Claude Code 时把 `codex` 换为 `claude`。只在一个项目使用时，在命令后加 `--project "项目路径"`。已有同名目录时，安装会停止，保留本地修改。

## 打包单个 Skill

在本地 Git 仓库里，工具会自动识别 `skills/<名称>/SKILL.md`。新技能可以和 PubPowerLiter 放在同一层。核对准备公开的文件，提交到本地后，再单独打包。

```sh
python tools/skills.py pack pubpowerliter --output dist/pubpowerliter-demo.zip
```

工具只读取当前提交中的技能文件，保留顶层文件夹。打包不会上传文件或更新 GitHub。发布前请解压检查内容，尤其是示例数据、个人路径和登录信息。

## 更新与反馈

从[版本记录](https://github.com/liuxuefei99/PowerLiter/releases)选择需要的版本。更新前先将旧版移出技能目录，保留自己的修改，再安装新版。

[提交问题](https://github.com/liuxuefei99/PowerLiter/issues/new)时，请写明技能名、使用的客户端、操作系统和出错步骤。可以附脱敏后的报错信息，请勿上传登录凭据、个人文献库或未公开的数据。
