# PicPowerLiter · 本地工具

从解压后的 `picpowerliter` 目录运行以下命令。示例使用随包的扎龙照片，文件保留在本机。第二次运行时请换一个输出文件名。

## 列出任务

Python 3.10 或更高版本即可。按实际照片路径替换示例，路径有空格时加引号。

```sh
python scripts/plan.py --list
python scripts/plan.py examples/zhalong/original.jpg --styles 11 13 14 29 --place 扎龙湿地 --out plan.md
```

省略 `--styles` 就会列出 24 件作品。多张照片写在同一个命令中，放在选项之前。每张照片使用不同的文件名。地点不同时分开运行，未填地点时 14 标为待补。省略 `--out` 可直接在终端查看。

这一步只读目录和文件属性。图像工具需要另外读取原片并逐幅创作。没有图像工具时也可以把[风格要求](styles.json)和原片一起交给自己选择的图片编辑器。

## 安装本地绘图依赖

以下两个脚本用到 Pillow 和 NumPy。可在已有的 Python 虚拟环境中安装。

```sh
python -m pip install "Pillow>=10.1" "numpy>=1.24"
```

## 14 · 地理纪行

```sh
python scripts/compose_map_overlay.py --source examples/zhalong/original.jpg --geojson examples/zhalong/region.geojson --layout examples/zhalong/atlas.json --output zhalong-map.png --layer zhalong-layer.png
```

得到合成图 `zhalong-map.png` 和透明图层 `zhalong-layer.png`。脚本检查了图层外的像素是否保持不变。中文地名需要中文字体，若未自动找到，将环境变量 `PICPOWERLITER_CJK_FONT` 设为本机可用的中文字体文件完整路径。小尺寸样例的字距可能与图库中的大图缩略版不同。

**换地点时同时换数据和布局。** 先确认照片所在区域，再准备含至少两类真实地理要素的 GeoJSON 和[布局文件](renderer-layout.md)。按画面留白调整地图区、文字和标记。核对数据来源与署名，缺少定位依据时只标区域。不能沿用扎龙的地理信息。

[示例区域数据](../examples/zhalong/region.geojson)来自 [VersaTiles](https://versatiles.org/)，地图数据 © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright)。该区域数据按 [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/) 提供。

## 23 · 笔触油画

```sh
python scripts/brushwork.py examples/zhalong/original.jpg --out painting --seed 23
```

生成 `painting.svg` 和 `painting.png`。在矢量编辑器中打开 SVG，分别编辑底色笔触、主体和高光三组路径。最长边限制在 1200 像素以内。改变 `--seed` 可以试不同的笔触排布，保留同一环境、输入与种子便于重复运行。

图库的第 23 幅来自早期版本。这里重新编写的绘制算法根据局部明暗与轮廓调整笔触，成片会有差异。

[返回使用指南](../README.md)
