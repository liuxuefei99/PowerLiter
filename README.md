# Research Skills · 刘雪飞的科研技能库

[刘雪飞 Xuefei Liu](https://github.com/liuxuefei99)　·　[个人主页](https://liuxuefei99.github.io/)　·　[安装](#安装)　·　[版本与下载](https://github.com/liuxuefei99/knowledge-base/releases)　·　[反馈问题](https://github.com/liuxuefei99/knowledge-base/issues)

这里收录我在科研中反复使用的 Skills。每个技能可以单独下载，附使用示例和源码。

## 技能目录

| Skill | 适合用来做什么 | 直接使用 |
| :--- | :--- | :--- |
| **[PubPowerLiter](https://github.com/liuxuefei99/knowledge-base/tree/main/skills/pubpowerliter)** | 按 DOI、PMID 或文献清单建档，整理全文、补图和附表，记录还缺哪些材料 | [下载 ZIP](https://github.com/liuxuefei99/knowledge-base/releases/download/pubpowerliter-2026.12.15/pubpowerliter.zip) · [看示例](https://github.com/liuxuefei99/knowledge-base/tree/main/skills/pubpowerliter#离线示例) |

## 试用 PubPowerLiter

读完一篇论文，过几个月再回来看，常常要重新找附表、核对全文版本，或者确认作者有没有公开代码。我把这些检查放进了 PubPowerLiter。

示例用的是我们发表在 *Cancer Letters* 的[神经母细胞瘤论文](https://pubmed.ncbi.nlm.nih.gov/41985871/)。[安装](#安装)后，把下面这段话发给 Codex 就能试用，不需要登录期刊网站。

```text
使用 $pubpowerliter，只做离线练习。在当前项目新建一个示例目录，
用技能附带的 examples/paper.json 建档，把 examples/demo.csv 作为模拟附表导入两次。
告诉我最终保存了几份附表、有没有全文，还有哪些材料需要核对。不要联网。
```

预期会留下 **1 份模拟附表**，并提示尚未取得全文。示例包只含公开书目信息和模拟表格。

[实际论文怎么整理](https://github.com/liuxuefei99/knowledge-base/tree/main/skills/pubpowerliter#示例指令)　·　[命令行练习](https://github.com/liuxuefei99/knowledge-base/tree/main/skills/pubpowerliter#离线示例)　·　[归档状态说明](https://github.com/liuxuefei99/knowledge-base/tree/main/skills/pubpowerliter#归档清单)　·　[查看 SKILL.md](skills/pubpowerliter/SKILL.md)

## 安装

**下载单个技能**　从上表下载 ZIP，解压后复制整个 `pubpowerliter` 文件夹。根据使用范围选一个位置即可。

| 客户端 | 仅当前项目 | 当前用户的所有项目 |
| :--- | :--- | :--- |
| [Codex](https://developers.openai.com/codex/skills/) | `.agents/skills/` | `~/.agents/skills/` |
| [Claude Code](https://code.claude.com/docs/en/skills) | `.claude/skills/` | `~/.claude/skills/` |

以 Codex 项目为例，复制后应能直接看到 `.agents/skills/pubpowerliter/SKILL.md`。在 Claude Code 中输入 `/pubpowerliter` 调用。离线脚本需要 Python 3.10 或更新版本。联网查文献前请看[浏览器与机构访问说明](skills/pubpowerliter/references/browser-access.md)。

**已经克隆了这个仓库**　也可以在仓库根目录用 Git 和 Python 安装。下列命令先列出可用技能，再为当前用户安装 PubPowerLiter。

```sh
python tools/skills.py list
python tools/skills.py install pubpowerliter --client codex
```

使用 Claude Code 时把 `codex` 换为 `claude`。只在一个项目使用时，在命令后加 `--project "项目路径"`。已有同名目录时，安装会停止，保留本地修改。

## 打包单个 Skill

在本地 Git 仓库里，工具会自动识别 `skills/<名称>/SKILL.md`。新技能可以和 PubPowerLiter 放在同一层。核对准备公开的文件，提交到本地后，再单独打包。

```sh
python tools/skills.py pack pubpowerliter --output dist/pubpowerliter-demo.zip
```

工具只读取当前提交中的技能文件，保留顶层文件夹。打包不会上传文件或更新 GitHub。发布前请解压检查内容，尤其是示例数据、个人路径和登录信息。

## 更新与反馈

从[版本记录](https://github.com/liuxuefei99/knowledge-base/releases)选择需要的版本。更新前先将旧版移出技能目录，保留自己的修改，再安装新版。

[提交问题](https://github.com/liuxuefei99/knowledge-base/issues/new)时，请写明技能名、使用的客户端、操作系统和出错步骤。可以附脱敏后的报错信息，请勿上传登录凭据、个人文献库或未公开的数据。
