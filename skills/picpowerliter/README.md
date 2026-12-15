# PicPowerLiter

PicPowerLiter 是一款用于 Codex 和 Claude Code 的照片创作 Skill。

**上传一张照片，从 24 种风格里任选。选几种，就分别出几张图。**

当然，你也可以选择「全部 24」，用同一张原片生成 **24 张风格各异的照片**。

[下载 Skill 和风格选择器](https://github.com/liuxuefei99/PowerLiter/releases/download/picpowerliter-2026.12.15.1/picpowerliter.zip)　·　[安装](#换成你的照片)　·　[看全部 24 种效果](examples/README.md)

比如，在 Codex 里附上照片，再发这条指令。

```text
$picpowerliter 把这张照片做成 11 旅行贴纸、17 双色组画和 28 日光插画。
分别从原图创作，保存成三张独立图片。
```

| 输入 · 一张照片 | 输出 1 · 旅行贴纸 | 输出 2 · 双色组画 | 输出 3 · 日光插画 |
| :---: | :---: | :---: | :---: |
| [<img src="examples/zhalong/original.jpg" width="220" alt="输入 · 一张照片">](examples/zhalong/original.jpg) | [<img src="examples/zhalong/11.png" width="220" alt="输出 1 · 旅行贴纸">](examples/zhalong/11.png) | [<img src="examples/zhalong/17.jpg" width="220" alt="输出 2 · 双色组画">](examples/zhalong/17.jpg) | [<img src="examples/zhalong/28.jpg" width="220" alt="输出 3 · 日光插画">](examples/zhalong/28.jpg) |

示例原片由刘雪飞摄于扎龙湿地。换成你拍的街景、宠物或旅行合影，也可以用同一句指令。

## 换成你的照片

1. **安装**　[下载 ZIP](https://github.com/liuxuefei99/PowerLiter/releases/download/picpowerliter-2026.12.15.1/picpowerliter.zip) 并解压。把整个 `picpowerliter` 文件夹复制到项目中的 `.agents/skills/`（Codex）或 `.claude/skills/`（Claude Code）。
2. **选风格**　打开解压后的 `picpowerliter/examples/index.html`，看原片与成片对照，选中喜欢的风格，复制指令。也可以直接说出风格名。
3. **发照片**　在装好 Skill 的客户端里附上自己的照片，粘贴指令并发送。Codex 用 `$picpowerliter`，Claude Code 用 `/picpowerliter`。

生成式创作需要客户端配有能编辑原图的图像工具。风格选择器可以离线使用，只负责预览效果和生成指令。

## 按用途选风格

| 想做什么 | 可以这样说 |
| :--- | :--- |
| 给旅行照加一点故事 | [13 钢笔小故事](examples/README.md#把照片做成旅行纪念) · 让画里的小人和照片中的景物发生互动。 |
| 做一张电影海报 | [21 复古电影海报](examples/README.md#做一张海报) · 用原片里的主体做主角，帮我取个简短片名。 |
| 想保留原片，也想要手绘版 | [22 水彩双联页](examples/README.md#保留原片再配一幅画) · 一边放原片，一边画成水彩，拼成一幅。 |
| 想比较白天和夜晚 | [28 日光插画](examples/README.md#试试不同的画材)和 [29 月夜木刻](examples/README.md#做一张海报) · 保留相同的主体和视角，各出一张。 |

记住编号后，可以省略风格名。

```text
$picpowerliter 用我上传的照片做 13、21、29，每种一张。
```

| 13 · 钢笔小故事 | 21 · 复古电影海报 | 29 · 月夜木刻 |
| :---: | :---: | :---: |
| [<img src="examples/zhalong/13.jpg" width="280" alt="13 · 钢笔小故事">](examples/zhalong/13.jpg) | [<img src="examples/zhalong/21.jpg" width="280" alt="21 · 复古电影海报">](examples/zhalong/21.jpg) | [<img src="examples/zhalong/29.png" width="280" alt="29 · 月夜木刻">](examples/zhalong/29.png) |

[按用途浏览全部 24 种风格](examples/README.md)　·　[查看两个示例的实际提示词](examples/prompts.md)　·　[作品来源](references/credits.md)

## 本地工具

- **14 地理纪行**　提供地点和对应的地图数据，生成带地图的照片和独立透明图层。
- **23 笔触油画**　用自己的图片生成可编辑的分层 SVG 和 PNG 预览。
- **批量计划**　给多张照片列出创作清单和输出文件名，方便核对进度。

[安装绘图依赖与运行命令](references/tools.md) · [Skill 执行说明](SKILL.md)
