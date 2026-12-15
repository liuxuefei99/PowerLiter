"""Paint one source as layered SVG brush marks and a matching PNG preview."""

import argparse
from math import atan2, cos, hypot, pi, sin
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageOps


# The SVG viewBox and antialiased preview share this integer coordinate grid.
SCALE = 3
PAPER = (248, 245, 235)


def load_photo(path):
    with Image.open(path) as photo:
        photo.thumbnail((1200, 1200), Image.Resampling.LANCZOS)
        source = ImageOps.exif_transpose(photo).convert("RGBA")
    canvas = Image.new("RGB", source.size, PAPER)
    canvas.paste(source, mask=source.getchannel("A"))
    return canvas


def tint(rgb, light):
    # A slightly warmer lit side and cooler shadows, with some pigment variation.
    warm = (sum(rgb) / 765 - 0.5) * 12
    return tuple(max(0, min(255, round(c + light + shift)))
                 for c, shift in zip(rgb, (warm, 0, -warm)))


def paint(photo, svg, png, seed):
    rng = np.random.default_rng(seed)
    w, h = photo.size
    sw, sh = SCALE * w, SCALE * h
    base = photo.resize((1, 1), Image.Resampling.BOX).getpixel((0, 0))
    preview = Image.new("RGB", (sw, sh), base)
    draw = ImageDraw.Draw(preview)
    svg.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
              f'viewBox="0 0 {sw} {sh}">\n')
    svg.write(f'<rect width="{sw}" height="{sh}" fill="#{bytes(base).hex()}"/>\n')

    def stroke(x, y, angle, length, width, bend, rgb):
        # Uneven tips, a bowed centre, and a tapered return edge.
        a, b = cos(angle) * SCALE, sin(angle) * SCALE
        points = []
        for u, v in ((-.5, -.1), (-.36, -.41), (-.08, -.5), (.22, -.44),
                     (.48, -.26), (.39, -.13), (.53, .02), (.35, .31),
                     (.09, .48), (-.26, .41), (-.45, .28)):
            dx, dy = length * u, width * v + bend * (1 - 4 * u * u)
            points.append((round(x * SCALE + a * dx - b * dy),
                           round(y * SCALE + b * dx + a * dy)))
        draw.polygon(points, fill=rgb)
        coords = " ".join(f"{px},{py}" for px, py in points)
        svg.write(f'<path fill="#{bytes(rgb).hex()}" d="M{coords}Z"/>\n')

    # Paint broad colour masses first, then shorter marks along local contours.
    for layer, divisions, span, thickness in (
        ("ground", 26, 4.4, 2.9),
        ("body", 64, 3.8, 1.75),
        ("accents", 145, 3.2, 1.05),
    ):
        step = max(2, round(max(w, h) / divisions))
        smooth = photo.filter(ImageFilter.GaussianBlur(step * .24))
        grey = np.asarray(smooth.convert("L"), dtype=np.float32)
        r = max(1, int(step * .4))
        ys, xs = np.mgrid[0:h:step, 0:w:step]
        xs = np.minimum(w - 1, xs + rng.integers(step, size=xs.shape)).ravel()
        ys = np.minimum(h - 1, ys + rng.integers(step, size=ys.shape)).ravel()
        gx = grey[ys, np.minimum(xs + r, w - 1)] - grey[ys, np.maximum(xs - r, 0)]
        gy = grey[np.minimum(ys + r, h - 1), xs] - grey[np.maximum(ys - r, 0), xs]
        svg.write(f'<g id="{layer}">\n')
        for i in rng.permutation(len(xs)):
            x, y = int(xs[i]), int(ys[i])
            edge = min(1., hypot(gx[i], gy[i]) / 65)
            if layer == "accents" and rng.random() > .18 + .82 * edge:
                continue
            # Flat areas flow in waves. At an edge, follow its tangent modulo pi.
            flow = .45 * sin(7 * y / h + 4 * x / w) + .23 * cos(9 * x / w)
            tangent = atan2(gy[i], gx[i]) + pi / 2
            angle = flow + min(1., 2 * edge) * ((tangent - flow + pi / 2) % pi - pi / 2)
            angle += rng.normal(0, .23 - .16 * edge)
            length = step * span * rng.uniform(.68, 1.31) * (1 - .24 * edge)
            width = step * thickness * rng.uniform(.76, 1.25) * (1 - .5 * edge)
            bend = width * rng.uniform(-.32, .32)
            source = photo if layer == "accents" else smooth
            color = tint(source.getpixel((x, y)), rng.normal(0, 6))
            stroke(x, y, angle, length, width, bend, color)
            if layer != "ground" and rng.random() < .38:
                offset = width * rng.uniform(-.28, .28)
                glint = tint(color, rng.uniform(8, 24) if offset < 0 else -12)
                stroke(x - sin(angle) * offset, y + cos(angle) * offset, angle,
                       .82 * length, .11 * width, bend, glint)
        svg.write("</g>\n")
    svg.write("</svg>\n")
    preview.resize((w, h), Image.Resampling.LANCZOS).save(png, format="PNG")


def main():
    parser = argparse.ArgumentParser(description="将照片转为可编辑的分层 SVG 笔触，另存 PNG 预览。")
    parser.add_argument("photo", type=Path, help="Pillow 可读取的照片")
    parser.add_argument("--out", required=True, help="输出文件前缀，例如 painting")
    parser.add_argument("--seed", type=int, default=23, help="非负随机种子，默认 23")
    args = parser.parse_args()
    if args.seed < 0:
        parser.error("随机种子必须为非负整数")
    vector, preview = Path(args.out + ".svg"), Path(args.out + ".png")
    created = []
    try:
        photo = load_photo(args.photo)
        with vector.open("x", encoding="utf-8", newline="\n") as svg:
            created.append(vector)
            with preview.open("xb") as png:
                created.append(preview)
                paint(photo, svg, png, args.seed)
    except BaseException as error:
        for path in created:
            path.unlink(missing_ok=True)
        if isinstance(error, FileExistsError):
            parser.error("输出文件已存在，请换用新的 --out 前缀")
        if isinstance(error, (OSError, ValueError, Image.DecompressionBombError)):
            parser.error(str(error))
        raise
    print(vector.name, preview.name)


if __name__ == "__main__":
    main()
