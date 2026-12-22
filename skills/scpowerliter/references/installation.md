# 自动准备软件

在原生 Linux x86-64 服务器启动。需要 Python 3.10 以上。自动解压 Cell Ranger、BD 或 Eagle 时，Python 必须支持 `tarfile.data_filter`，推荐 3.12 或更高版本。给安装目录和项目数据盘留足空间。原始数据、软件和参考均由 Linux 直接获取。

启动器先检查配置中的路径、现有安装及 `PATH`。缺什么就补什么，安装目录为指定前缀下的 `install/`。不要求 sudo，不修改登录脚本或已有 conda 环境。下次复用同一个前缀即可。

| 用途 | 自动准备的内容 |
| --- | --- |
| 10x | 从已获授权的安装包解压 Cell Ranger 9.0.0，检查版本 |
| BD WTA | [BD 官方 Linux 安装包](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/resources/pipeline_install_bundle.html)，检查 `rhapsody pipeline` 和随包 STAR |
| 新格元 V2 | 单独建立 [CeleScope 2.2.2 环境](https://github.com/singleron-RD/CeleScope/tree/v2.2.2)，检查 `starsolo` 和 `mkref` |
| 定量复核与 loom | [velocyto.py 0.17.17](https://bioconda.github.io/recipes/velocyto.py/README.html)、pysam、h5py、samtools、htslib、bcftools 和 cellsnp-lite |
| 分相与 CNV | [Eagle 2.4.1](https://alkesgroup.broadinstitute.org/Eagle/) 及 hg38 遗传图谱、R 4.4、[Numbat 1.5.2](https://bioconda.github.io/recipes/r-numbat/README.html) 及依赖 |

软件环境由已安装的 micromamba、mamba 或 conda 建立。没有包管理器时自动从[官方源](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)获取 micromamba。使用 conda-forge 与 bioconda，CeleScope 另需访问 GitHub 和 PyPI。BD 和新格元的 STAR 版本分别记录，定量统一按 GRCh38-2020-A 的 36,601 个基因验收。

## 10x 首次使用

如果服务器找不到 Cell Ranger 9.0.0，从 [10x 下载页](https://www.10xgenomics.com/support/software/cell-ranger/downloads)取得授权。将 `cellranger-9.0.0.tar.gz` 或 `cellranger-9.0.0.tar.xz` 放在安装前缀的 `packages/` 下，脚本会自动发现。Linux 服务器上的安装包放在其他位置时，可在启动前执行

```bash
export SCPOWERLITER_CELLRANGER_PACKAGE=/srv/packages/cellranger-9.0.0.tar.gz
```

也可以用安全方式把厂商提供的临时 HTTPS 下载链接传给同一环境变量。不要把签名链接写入配置、公开脚本或聊天记录。只有 10x 需要这一步，已安装的可执行文件可直接复用。

## 复用已有服务器

将可执行文件目录加入 `PATH`，或在站点配置中按需提供下列字段。路径均为例子，用实际路径替换。未提供的工具由安装器查找。

| 配置字段 | 示例 |
| --- | --- |
| `tools.python` | `/opt/envs/velocity/bin/python` |
| `tools.rscript`、`tools.r_libs_user` | `/opt/R/bin/Rscript`、`/opt/R/site-library` |
| `tools.samtools`、`tools.cellsnp_lite` | `/opt/hts/bin/samtools`、`/opt/hts/bin/cellsnp-lite` |
| `tools.cellranger` | `/opt/cellranger-9.0.0/cellranger` |
| `tools.rhapsody` | `/opt/bd/rhapsody` |
| `tools.singleron_bin` | `/opt/envs/celescope/bin` |
| `references.eagle`、`references.gmap` | `/opt/Eagle_v2.4.1/eagle`、`/opt/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz` |

BD 官方链接会随版本更新。复用指定的 BD 4.0 或 Eagle 安装包时，可分别设置 `SCPOWERLITER_BD_PACKAGE` 或 `SCPOWERLITER_EAGLE_PACKAGE`，取值为可信安装包的 Linux 绝对路径或 HTTPS 链接。

若软件源不可达，先检查服务器出网与有效授权，再从同一入口重试。若已有安装不兼容，指定另一个安装前缀或修复相应环境。手动准备见[基础环境和参考](setup.md)、[BD](bd.md)、[新格元](singleron.md) 和 [Numbat](numbat.md)。
