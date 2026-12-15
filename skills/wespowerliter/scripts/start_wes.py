"""Plan one Linux WES run. Inspect paths and file metadata only. No tool is executed."""

import argparse
import html
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import shutil
import stat
import sys


MATE = re.compile(r"(?:.+[_.-])?R?([12])(?:_\d{3})?\.(?:fastq|fq)\.gz", re.I)
TOOLS = {"fastp": "qc", "bwa": "map", "samtools": "map", "gatk": "map", "java": "map",
         "bcftools": "call", "tabix": "call", "bgzip": "call"}
FASTA = "Homo_sapiens_assembly38.fasta"
VCFS = {
    "Homo_sapiens_assembly38.dbsnp138.vcf.gz": "map",
    "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz": "map",
    "af-only-gnomad.hg38.vcf.gz": "call",
    "1000g_pon.hg38.vcf.gz": "optional",
}


def absolute(value):
    if not value.strip() or not value.isprintable():
        raise argparse.ArgumentTypeError("Expected a nonempty, single-line path")
    try:
        path = Path(value).expanduser().absolute()
        if ".." in path.parts:
            path = path.resolve()
    except (RuntimeError, OSError) as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc
    if not str(path).isprintable():
        raise argparse.ArgumentTypeError("Control characters in path")
    return path


def arguments():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--project", required=True, type=absolute, help="Project root")
    for name in ("r1", "r2", "normal-r1", "normal-r2"):
        p.add_argument("--" + name, type=absolute, help="One compressed .fq.gz or .fastq.gz file")
    p.add_argument("--sample", default="T01", help="Tumor ID (default T01)")
    p.add_argument("--normal", help="Normal ID (default N01 when paired)")
    p.add_argument("--refs", type=absolute, help="Reference folder (default PROJECT/refs/hg38)")
    p.add_argument("--targets", type=absolute, help="Capture BED for this exome kit and assembly")
    p.add_argument("--env", type=absolute, help="Software prefix (default PROJECT/env)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", type=absolute, help="New plan folder (default PROJECT/plan)")
    p.add_argument("--demo", action="store_true", help="Use fictional file names, no FASTQ required")
    p.add_argument("--paired", action="store_true", help="Include a fictional control with --demo")
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be positive")
    if a.demo:
        if any((a.r1, a.r2, a.normal_r1, a.normal_r2)):
            p.error("--demo cannot take FASTQ paths")
    else:
        if a.paired:
            p.error("--paired is for --demo only. Provide --normal-r1 and --normal-r2 instead.")
        if not a.r1 or not a.r2 or bool(a.normal_r1) != bool(a.normal_r2):
            p.error("Provide both --r1 and --r2, and both normal mates if available")
        if (sys.platform != "linux" or "microsoft" in os.uname().release.lower()
                or os.environ.get("WSL_INTEROP") or os.environ.get("WSL_DISTRO_NAME")):
            p.error("Use Linux for real inputs or --demo for a file-free example")
        a.paired = bool(a.normal_r1)
    if not a.paired and a.normal is not None:
        p.error("--normal requires a control pair")
    if a.paired and a.normal is None:
        a.normal = "N01"
    for name in (a.sample, a.normal):
        if name is not None and not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            p.error("IDs must begin with a letter or digit and contain only A-Z, a-z, 0-9, _, . or -")
    if a.paired and a.sample.casefold() == a.normal.casefold():
        p.error("Tumor and normal IDs must be different")
    a.out = a.out or a.project / "plan"
    if a.demo and os.name == "nt":
        # The output folder is real. Everything in the example config is a Linux path.
        a.project = PurePosixPath("/demo", a.project.name or "project")
        for field in ("env", "refs", "targets"):
            path = getattr(a, field)
            if path:
                setattr(a, field, a.project / (path.name or field))
    if a.demo:
        def virtual_pair(name):
            return tuple(a.project / "raw" / name / f"{name}_R{i}.fastq.gz" for i in (1, 2))
        a.targets = a.targets or a.project / "demo.hg38.bed"
        a.r1, a.r2 = virtual_pair(a.sample)
        if a.paired:
            a.normal_r1, a.normal_r2 = virtual_pair(a.normal)
    a.env = a.env or a.project / "env"
    a.refs = a.refs or a.project / "refs" / "hg38"
    if not a.demo and (a.project == Path("/") or ":" in str(a.env)):
        p.error("Use a dedicated project and a software prefix without ':'")
    return p, a


def check_pairs(a):
    seen = set()
    pairs = [(a.r1, a.r2)]
    if a.paired:
        pairs.append((a.normal_r1, a.normal_r2))
    for pair in pairs:
        keys = []
        for i, path in enumerate(pair, start=1):
            m = MATE.fullmatch(path.name)
            if not m or int(m[1]) != i:
                raise ValueError(f"Expected mate R{i} with a terminal read marker: {path}")
            keys.append((path.parent.resolve(), path.name[:m.start(1)], path.name[m.end(1):]))
            info = path.stat()
            if not stat.S_ISREG(info.st_mode) or not info.st_size or not os.access(path, os.R_OK):
                raise ValueError(f"Expected a readable, nonempty FASTQ file: {path}")
            identity = (info.st_dev, info.st_ino)
            if identity in seen:
                raise ValueError(f"Repeated input file: {path}")
            seen.add(identity)
        if keys[0] != keys[1]:
            raise ValueError(f"Mates must share a directory, prefix, lane, chunk and extension: {pair}")
    if a.targets and not a.targets.name.endswith(".bed"):
        raise ValueError("Provide the matching uncompressed hg38 .bed file")
    if a.targets and a.targets.is_file():
        info = a.targets.stat()
        if (info.st_dev, info.st_ino) in seen:
            raise ValueError("Capture BED and FASTQ inputs must be different files")


def config(a):
    values = dict(ROOT=a.project, R1=a.r1, R2=a.r2, NORMAL_R1=a.normal_r1,
                  NORMAL_R2=a.normal_r2, SAMPLE=a.sample, NORMAL=a.normal,
                  REFDIR=a.refs, TARGETS=a.targets, ENV_DIR=a.env,
                  THREADS=a.threads, DEMO=int(a.demo))
    return "".join(f"{key}={shlex.quote(str(val) if val is not None else '')}\n"
                   for key, val in values.items())


def code(path):
    return "<code>" + html.escape(str(path)).replace("|", "&#124;") + "</code>"


def file_status(path, executable=False):
    try:
        info = path.stat()
    except FileNotFoundError:
        return "缺失"
    except OSError:
        return "无法检查"
    if not stat.S_ISREG(info.st_mode) or not info.st_size:
        return "目录或空文件"
    if not os.access(path, os.X_OK if executable else os.R_OK):
        return "不可执行" if executable else "不可读"
    return "已找到"


def reference_files():
    for suffix in ("", ".fai", ".amb", ".ann", ".bwt", ".pac", ".sa"):
        yield FASTA + suffix, "map"
    yield "Homo_sapiens_assembly38.dict", "map"
    for name, stage in VCFS.items():
        yield name, stage
        yield name + ".tbi", stage


def report(a):
    missing = set()
    inputs, tools, refs = [], [], []
    for sample, r1, r2 in ((a.sample, a.r1, a.r2), (a.normal, a.normal_r1, a.normal_r2)):
        if sample:
            for label, path in (("R1", r1), ("R2", r2)):
                inputs.append((f"{sample} {label}", "虚构路径" if a.demo else "已找到", path))
    bed = "未指定" if not a.targets else "演示未检查" if a.demo else file_status(a.targets)
    inputs.append(("捕获 BED", bed, a.targets))
    if bed != "已找到" or not a.paired:
        missing.add("call")
    for name, stage in TOOLS.items():
        path = a.env / "bin" / name
        status = "演示未检查" if a.demo else file_status(path, executable=True)
        if not a.demo and status != "已找到":
            elsewhere = shutil.which(name)
            if elsewhere:
                path = Path(elsewhere).absolute()
                status = file_status(path, executable=True)
        if status != "已找到":
            missing.add(stage)
        tools.append((f"{name} ({stage})", status, path))
    for filename, stage in reference_files():
        path = a.refs / filename
        status = "演示未检查" if a.demo else file_status(path)
        if status != "已找到":
            missing.add(stage)
        refs.append(("PoN（可选）" if stage == "optional" else stage, status, path))

    if a.demo:
        limit = "演示模式，仅可用 --dry-run 预览。真实项目请在 Linux 上用实际路径另建计划。"
    elif "qc" in missing:
        limit = "尚缺 fastp，先准备软件环境。"
    elif "map" in missing:
        limit = "可先做 fastp 质控。比对及 BQSR 所需软件或参考文件尚未备齐。"
    elif "call" in missing:
        limit = "可依次做质控、比对、标记重复读段和 BQSR。配对变异检测条件尚未满足。"
    else:
        limit = "已找到质控、比对、BQSR 和配对变异检测所需的输入路径。"
    lines = ["# WES 分析计划", "", f"**{limit}**", "",
             f"项目 {code(a.project)}　·　样本 {code(a.sample)}　·　对照 {code(a.normal or '无')}　·　{a.threads} 线程", "",
             "仅核对文件名、文件状态与程序路径。未读取序列、核对版本、下载资源或启动分析。", ""]
    if not a.paired:
        lines.extend(["一对 R1/R2 来自一个样本。默认先做质控、比对和 BQSR。做配对分析需补同一病例的正常对照。"
                      "只有确认该样本为肿瘤且接受无配对对照的限制后，才可单独选择 tumor-only。", ""])
    if a.demo:
        lines.extend(["演示中的 FASTQ 与捕获 BED 路径只用于展示命令。", ""])
    elif bed != "已找到":
        lines.extend(["请向测序方核实捕获试剂盒及对应 hg38 靶区 BED。参考资源包不含项目专用 BED，不能用全外显子通用区间替代。", ""])
    if not a.demo and "optional" in missing:
        lines.extend(["PoN 与索引未配齐。使用前请确认是否补齐，缺少时无法应用该项背景过滤。", ""])

    for heading, table in (("输入", inputs), ("软件", tools), ("hg38 参考文件", refs)):
        lines.extend([f"## {heading}", "", "| 项目 | 状态 | 完整路径 |", "| --- | --- | --- |"])
        for name, status, path in table:
            lines.append(f"| {code(name)} | {status} | {code(path) if path else '—'} |")
        lines.append("")

    cfg = shlex.quote(str(a.out / "config.sh"))
    if os.name == "nt":
        try:
            cfg = shlex.quote(Path(os.path.relpath(a.out / "config.sh")).as_posix())
        except ValueError:  # The output is on a different Windows drive.
            cfg = '"$CONFIG_PATH"'
            lines.extend(["请先将 CONFIG_PATH 设为演示配置 config.sh 在 Linux 上的完整路径。", ""])
    lines.extend(["## 下一步", "", "在技能目录中使用以下命令。真实项目只在获授权的 Linux 服务器运行。", ""])
    install = any(status != "已找到" for _, status, _ in tools)
    needed = {"map", "call"} if a.paired else {"map"}
    download = any(status != "已找到" for name, status, _ in refs if name in needed)
    if not a.demo and (install or download):
        action = "all" if install and download else "install" if install else "refs"
        lines.extend(["确认软件安装位置、参考来源和可用空间后再执行。运行后换一个 --out 目录重新检查。", "",
                      "```sh", f"bash scripts/setup_wes.sh {cfg} {action}", "```", ""])
    lines.extend(["`qc` 运行 fastp。`map` 使用质控结果做比对、标记重复读段和 BQSR。"
                  "`call` 使用比对结果做配对变异检测。`all` 按顺序执行当前样本适用的阶段。", "",
                  "预览分析步骤。请先核对样本身份、配对关系和捕获区域。", "",
                  "```sh", f"bash scripts/run_wes.sh {cfg} all --dry-run", "```", ""])
    if not a.demo:
        steps = ["all"]
        if a.paired and bed != "已找到":
            steps = ["qc", "map"]
            lines.extend(["未找到匹配的 BED，先运行 qc 和 map。补齐 BED 后再运行 call。", ""])
        lines.extend(["补齐上述必需输入、确认资源和授权后执行", "", "```sh",
                      *(f"bash scripts/run_wes.sh {cfg} {s}" for s in steps), "```", ""])
    return "\n".join(lines)


def main():
    parser, args = arguments()
    try:
        if not args.demo:
            check_pairs(args)
            for folder in (args.project, args.refs, args.env):
                if folder.exists() and not folder.is_dir():
                    parser.error(f"Expected directory: {folder}")
        plan = report(args)
        args.out.mkdir(mode=0o700, parents=True, exist_ok=False)
        for filename, text in (("config.sh", config(args)), ("PLAN.md", plan)):
            with (args.out / filename).open("x", encoding="utf-8", newline="\n") as output:
                output.write(text)
    except (OSError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
    print(args.out / "PLAN.md")


if __name__ == "__main__":
    main()
