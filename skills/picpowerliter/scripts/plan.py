"""Plan independent PicPowerLiter tasks without opening or uploading photos."""

import argparse
import json
from pathlib import Path
import re
import unicodedata


CATALOG = Path(__file__).resolve().parents[1] / "references" / "styles.json"
FORMATS = {".jpg", ".jpeg", ".jfif", ".png", ".webp", ".heic", ".heif", ".avif",
           ".tif", ".tiff", ".bmp", ".gif"}


def select_styles(ids):
    styles = {}
    for entry in json.loads(CATALOG.read_text(encoding="utf-8-sig")):
        number = entry["id"]
        if (not re.fullmatch(r"[0-9]{2}", number) or number in styles
                or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", entry["slug"])
                or entry["engine"] not in {"image", "map", "vector"}
                or not entry["name"].strip() or not entry["brief"].strip()):
            raise ValueError(f"请检查风格目录中的编号 {number}")
        styles[number] = entry
    if not styles:
        raise ValueError("风格目录为空")
    if not ids:
        return list(styles.values())
    if len(ids) != len(set(ids)):
        raise ValueError("风格编号重复，每种风格只需选择一次")
    missing = [number for number in ids if number not in styles]
    if missing:
        raise ValueError("未收录的编号 " + "、".join(missing) + "，请用 --list 查看目录")
    return [styles[number] for number in ids]


def sources(photos):
    seen, stems = set(), set()
    for path in photos:
        if not path.is_file() or path.suffix.lower() not in FORMATS:
            raise ValueError(f"找不到照片或扩展名不支持，请检查 {path.name}")
        info = path.stat()
        key = (info.st_dev, info.st_ino) if info.st_ino else path.resolve()
        if key in seen:
            raise ValueError(f"原片重复，请检查 {path.name}")
        seen.add(key)
        if not path.name.isprintable() or "`" in path.name:
            raise ValueError("请先移除文件名中的控制字符或反引号")
        stem = re.sub(r"[^\w.-]+", "-", unicodedata.normalize("NFC", path.stem)).strip(".-")
        if not stem or stem.casefold() in stems:
            raise ValueError(f"成片文件名为空或冲突，请重命名 {path.name}")
        stems.add(stem.casefold())
        yield path.name, stem


def plan(photos, styles, place):
    reserved = {unicodedata.normalize("NFC", p.name).casefold() for p in photos}
    lines = ["# PicPowerLiter · 创作计划", "",
             f"{len(photos)} 张原片 × {len(styles)} 种风格，共 {len(photos) * len(styles)} 件计划作品。",
             "每项都从对应原片开始。生成并核对成片后再勾选。"]
    for name, stem in sources(photos):
        lines.extend(["", f"## 原片 `{name}`"])
        for item in styles:
            number = item["id"]
            base = f"{stem}__{number}-{item['slug']}"
            if f"{base}.png".casefold() in reserved:
                raise ValueError(f"目标文件名冲突，请检查 {base}.png")
            reserved.add(f"{base}.png".casefold())
            files = f"`{base}.png`"
            note = ""
            if item["engine"] == "vector":
                files = f"`{base}.svg` 和预览 {files}（合计一件）"
            elif item["engine"] == "map":
                note = f" · `{place}`，先核对地图数据" if place else " · **待补地点，暂缓制作**"
            lines.extend(["", f"- [ ] **{number} · {item['name']}**{note}",
                          f"  - {item['brief']}", f"  - 目标文件 {files}"])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="离线生成创作计划。只检查文件路径，不读取原片或生成图片。")
    parser.add_argument("photos", nargs="*", type=Path, metavar="PHOTO", help="一张或多张原片")
    parser.add_argument("--list", action="store_true", help="列出可用风格")
    parser.add_argument("--styles", nargs="+", metavar="ID", help="空格分隔的两位编号，默认全部")
    parser.add_argument("--place", default="", help="本批照片的共同地点，供地理纪行使用")
    parser.add_argument("--out", type=Path, help="写入新的 Markdown 文件，默认输出到屏幕")
    args = parser.parse_args()
    try:
        styles = select_styles(args.styles)
        if args.list:
            if args.photos or args.place:
                parser.error("--list 只列目录，请移除原片和地点参数")
            text = "\n".join(f"- {s['id']} · {s['name']}" for s in styles)
        else:
            if not args.photos:
                parser.error("请提供照片路径，或用 --list 查看风格")
            place = args.place.strip()
            if not place.isprintable() or "`" in place:
                parser.error("地点请写在一行内，不含反引号")
            text = plan(args.photos, styles, place)
        if args.out:
            with args.out.open("x", encoding="utf-8") as stream:
                print(text, file=stream)
        else:
            print(text)
    except FileExistsError:
        parser.error("目标文件已存在，请更换 --out 文件名")
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
