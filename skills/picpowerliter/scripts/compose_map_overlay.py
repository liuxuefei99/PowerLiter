"""Compose a layered editorial atlas over an untouched photographic base.

Requires Pillow and NumPy. Geographic input is a verified regional GeoJSON
FeatureCollection; visual choices are supplied in a separate layout JSON.
"""
import argparse
from functools import lru_cache
import json
import math
import os
from pathlib import Path

import numpy as np
from PIL import Image, ImageChops, ImageDraw, ImageFont, ImageOps


def load_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def paths(geometry):
    kind = geometry['type']
    coordinates = geometry.get('coordinates', [])
    if kind == 'LineString':
        yield coordinates
    elif kind in ('Polygon', 'MultiLineString'):
        yield from coordinates
    elif kind == 'MultiPolygon':
        for polygon in coordinates:
            yield from polygon
    elif kind == 'GeometryCollection':
        for child in geometry['geometries']:
            yield from paths(child)


def polygons(geometry):
    if geometry['type'] == 'Polygon':
        yield geometry['coordinates']
    elif geometry['type'] == 'MultiPolygon':
        yield from geometry['coordinates']


@lru_cache(maxsize=48)
def get_font(size, family='serif'):
    fonts = {
        'serif': ('times.ttf', 'Times New Roman.ttf', 'DejaVuSerif.ttf'),
        'italic': ('timesi.ttf', 'Times New Roman Italic.ttf', 'DejaVuSerif-Italic.ttf'),
        'sans': ('segoeui.ttf', 'Arial.ttf', 'DejaVuSans.ttf'),
        'chinese': ('simsun.ttc', 'PingFang.ttc', 'NotoSansCJK-Regular.ttc', 'wqy-zenhei.ttc'),
    }
    pixels = max(8, round(size))
    if family == 'chinese' and os.environ.get('PICPOWERLITER_CJK_FONT'):
        return ImageFont.truetype(os.environ['PICPOWERLITER_CJK_FONT'], pixels)
    for candidate in fonts[family]:
        try:
            return ImageFont.truetype(candidate, pixels)
        except OSError:
            continue
    if family == 'chinese':
        raise ValueError('Set PICPOWERLITER_CJK_FONT to an installed CJK font file.')
    return ImageFont.load_default(size=pixels)


def text(draw, position, value, size, color, family='serif', spacing=0, anchor='left', knockout=0):
    if not value:
        return 0
    font = get_font(size, family)
    lengths = [draw.textlength(character, font=font) for character in value]
    width = sum(lengths) + max(0, len(value) - 1) * spacing
    x, y = position
    if anchor == 'center':
        x -= width / 2
    elif anchor == 'right':
        x -= width
    positions = []
    for character, length in zip(value, lengths):
        positions.append((character, x))
        x += length + spacing
    if knockout:
        for character, tx in positions:
            draw.text((tx, y), character, font=font, fill=(0, 0, 0, 0), anchor='lt',
                      stroke_width=max(1, round(knockout)), stroke_fill=(0, 0, 0, 0))
    for character, x in positions:
        draw.text((x, y), character, font=font, fill=color, anchor='lt')
    return width


def smooth_step(values):
    values = np.clip(values, 0, 1)
    return values * values * (3 - 2 * values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--geojson', required=True, type=Path)
    parser.add_argument('--layout', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--layer', required=True, type=Path)
    args = parser.parse_args()
    if any(p.suffix.lower() != '.png' for p in (args.output, args.layer)):
        parser.error('Use PNG for the artwork and its transparent layer.')
    if args.output.exists() or args.layer.exists():
        parser.error('Choose fresh output paths; existing images are preserved.')
    if args.output.resolve() == args.layer.resolve():
        parser.error('The artwork and independent layer need different paths.')
    layout = load_json(args.layout)
    document = load_json(args.geojson)
    if document.get('type') != 'FeatureCollection':
        parser.error('Supply a regional FeatureCollection, not an isolated outline.')
    features = document['features']
    roles = {feature.get('properties', {}).get('role') for feature in features}
    if len(roles.intersection({'water', 'contour', 'road', 'stream'})) < 2:
        parser.error('Regional context needs at least two genuine geographic layers.')
    with Image.open(args.source) as opened:
        profile = opened.info.get('icc_profile')
        base = ImageOps.exif_transpose(opened).convert('RGB')
    width, height = base.size
    unit = width / 3456
    viewport = layout['map_viewport']
    x0, y0, fw, fh = viewport
    if not (0 <= x0 < 1 and 0 <= y0 < 1 and 0 < fw <= 1 - x0 and 0 < fh <= 1 - y0):
        parser.error('Map viewport must fit inside the original image.')
    left, top, map_w, map_h = [round(value * dimension) for value, dimension in zip(viewport, [width, height, width, height])]
    west, south, east, north = layout['bbox']
    if not (-180 <= west < east <= 180 and -85 < south < north < 85):
        parser.error('Use an ordinary regional extent; preprocess antimeridian maps.')
    ref_lat = (south + north) / 2
    cos_lat = math.cos(math.radians(ref_lat))
    metres_x, metres_y = (east - west) * 111320 * cos_lat, (north - south) * 110574
    scale = min(map_w / metres_x, map_h / metres_y)
    offset_x, offset_y = (map_w - metres_x * scale) / 2, (map_h - metres_y * scale) / 2

    def project(point):
        lon, lat = point[:2]
        return offset_x + (lon - west) * 111320 * cos_lat * scale, offset_y + (north - lat) * 110574 * scale

    # Draw at 2x only within the map footprint for crisp, subpixel atlas lines.
    antialias = 2
    mapped = Image.new('RGBA', (map_w * antialias, map_h * antialias), (0, 0, 0, 0))
    drawing = ImageDraw.Draw(mapped)
    factor = unit * antialias
    stroke_scale = layout.get('stroke_scale', 1.6)
    if not isinstance(stroke_scale, (int, float)) or isinstance(stroke_scale, bool) or not math.isfinite(stroke_scale) or stroke_scale <= 0:
        parser.error('stroke_scale must be a positive finite number.')
    palette = layout.get('palette', {})
    colors = {
        'water_fill': palette.get('water_fill', [124, 156, 160, 18]),
        'water': palette.get('water', [37, 60, 66, 205]),
        'contour': palette.get('contour', [58, 74, 68, 113]),
        'index_contour': palette.get('index_contour', [47, 66, 60, 140]),
        'road': palette.get('road', [96, 79, 54, 202]),
        'minor_road': palette.get('minor_road', [72, 81, 67, 126]),
        'stream': palette.get('stream', [56, 94, 103, 139]),
        'label': palette.get('label', [43, 62, 70, 212]),
        'minor_label': palette.get('minor_label', [43, 62, 65, 210]),
    }

    def p2(point):
        px, py = project(point)
        return px * antialias, py * antialias

    for feature in features:
        if feature.get('properties', {}).get('role') != 'water':
            continue
        for polygon in polygons(feature['geometry']):
            drawing.polygon([p2(point) for point in polygon[0]], fill=tuple(colors['water_fill']))
            for hole in polygon[1:]:
                drawing.polygon([p2(point) for point in hole], fill=(0, 0, 0, 0))
    for role in ['contour', 'stream', 'road', 'water']:
        for feature in features:
            properties = feature.get('properties', {})
            if properties.get('role') != role:
                continue
            if role == 'contour':
                index = properties.get('elevation_m', 0) % 500 == 0
                color, stroke = colors['index_contour' if index else 'contour'], (1.7 if index else 1.2)
            elif role == 'road':
                main = properties.get('highway') in ['motorway', 'trunk', 'primary', 'secondary', 'tertiary']
                color, stroke = colors['road' if main else 'minor_road'], (3.5 if main else 1.5)
            else:
                color, stroke = colors[role], (3 if role == 'water' else 1.5)
            for ring in paths(feature['geometry']):
                if len(ring) > 1:
                    drawing.line([p2(point) for point in ring], fill=tuple(color), width=max(1, round(stroke * factor * stroke_scale)), joint='curve')

    indexed = {str(feature['properties'].get('osm_id')): feature for feature in features if feature.get('geometry', {}).get('type') == 'Point'}
    for entry in layout.get('place_labels', []):
        feature = indexed.get(str(entry['osm_id']))
        if feature is None:
            parser.error(f"Missing verified label feature {entry['osm_id']}")
        px, py = p2(feature['geometry']['coordinates'])
        properties = feature['properties']
        dx, dy = [value * factor for value in entry.get('offset', [14, -13])]
        color = tuple(colors['minor_label'])
        radius = 3.5 * factor
        if properties.get('role') == 'peak':
            drawing.polygon([(px, py - radius * 2), (px - radius * 1.6, py + radius), (px + radius * 1.6, py + radius)], fill=color)
        else:
            drawing.ellipse((px - radius, py - radius, px + radius, py + radius), outline=color, width=max(1, round(factor * stroke_scale)))
        english = entry.get('display_en', properties.get('name:en', ''))
        anchor = entry.get('anchor', 'left')
        text(drawing, (px + dx, py + dy), english, 40 * factor, color, spacing=1.7 * factor, anchor=anchor, knockout=2.5 * factor)
        if properties.get('name'):
            text(drawing, (px + dx, py + dy + 50 * factor), properties['name'], 32 * factor, color, 'chinese', spacing=2 * factor, anchor=anchor, knockout=2.5 * factor)

    lake_label = layout.get('water_label')
    if lake_label:
        px, py = p2(lake_label['point'])
        color = tuple(colors['label'])
        text(drawing, (px, py), lake_label['en'], 48 * factor, color, 'italic', 5.5 * factor, 'center')
        text(drawing, (px, py + 61 * factor), lake_label['local'], 32 * factor, color, 'chinese', 6 * factor, 'center')
    marker = layout['marker']
    if marker.get('precision') not in ['approximate_area', 'verified_gps']:
        parser.error('Marker precision must be approximate_area or verified_gps.')
    if marker['precision'] == 'verified_gps' and not marker.get('gps_evidence'):
        parser.error('Exact camera markers require a supplied GPS evidence description.')
    if marker['precision'] == 'approximate_area' and 'approx' not in marker.get('caption', '').lower():
        parser.error('An approximate regional marker must be visibly labelled approximate.')
    if not (west <= marker['point'][0] <= east and south <= marker['point'][1] <= north):
        parser.error('Location marker is outside the real map extent.')
    px, py = p2(marker['point'])
    radius = 10 * factor
    drawing.ellipse((px - radius, py - radius, px + radius, py + radius), fill=(181, 55, 48, 245))
    dx, dy = [value * factor for value in marker.get('offset', [23, -12])]
    text(drawing, (px + dx, py + dy), marker['caption'], 38 * factor, tuple(colors['label']), 'italic', 1.2 * factor, knockout=2.5 * factor)

    # Soft, asymmetric fade prevents a map-shaped sticker or a rectangular panel.
    mapped = mapped.resize((map_w, map_h), Image.Resampling.LANCZOS)
    yy, xx = np.mgrid[0:map_h, 0:map_w].astype(np.float32)
    xx /= max(1, map_w - 1)
    yy /= max(1, map_h - 1)
    fade = layout.get('fade', {})
    horizontal = smooth_step(xx / fade.get('left', 0.14))
    vertical = smooth_step((1 - yy) / fade.get('bottom', 0.27))
    # No dark/white rectangle: only the rendered ink and faint water receive alpha.
    alpha = np.asarray(mapped.getchannel('A'), dtype=np.float32)
    mapped.putalpha(Image.fromarray(np.uint8(np.clip(alpha * horizontal * vertical, 0, 255))))
    layer = Image.new('RGBA', base.size, (0, 0, 0, 0))
    layer.paste(mapped, (left, top))
    drawing = ImageDraw.Draw(layer)
    ink = tuple(colors['label'])
    header = layout['header']
    hx, hy = header['position'][0] * width, header['position'][1] * height
    text(drawing, (hx, hy), header['title'], 84 * unit, ink, spacing=14 * unit)
    for i, subtitle in enumerate(header.get('subtitles', [])):
        text(drawing, (hx, hy + (126 + 52 * i) * unit), subtitle, 30 * unit, ink, spacing=5 * unit)
    separator_y = hy + (145 + 52 * len(header.get('subtitles', []))) * unit
    drawing.line((hx, separator_y, hx + 75 * unit, separator_y), fill=ink, width=max(1, round(2 * unit)))
    text(drawing, (hx, separator_y + 45 * unit), header.get('local', ''), 45 * unit, ink, 'chinese', 7 * unit)
    for i, note in enumerate(header.get('notes', [])):
        text(drawing, (hx, separator_y + (133 + 37 * i) * unit), note, 22 * unit, ink, spacing=2.5 * unit)

    compass = layout.get('compass')
    if compass:
        cx, cy = compass[0] * width, compass[1] * height
        radius = 26 * unit
        stroke = max(1, round(1.8 * unit * stroke_scale))
        drawing.ellipse((cx - radius, cy - radius, cx + radius, cy + radius), outline=ink, width=stroke)
        drawing.line((cx, cy - radius * 1.35, cx, cy + radius * 1.35), fill=ink, width=stroke)
        drawing.line((cx - radius * 1.35, cy, cx + radius * 1.35, cy), fill=ink, width=stroke)
        text(drawing, (cx, cy - 68 * unit), 'N', 26 * unit, ink, anchor='center')
    scale_bar = layout.get('scale_bar')
    if scale_bar:
        sx, sy = scale_bar['position'][0] * width, scale_bar['position'][1] * height
        km = scale_bar.get('km', 2)
        if not isinstance(km, int) or isinstance(km, bool) or km <= 0:
            parser.error('Scale-bar distance must be a positive whole number of kilometres.')
        length = km * 1000 * scale
        if not (0 <= sx < sx + length + 80 * unit <= width and 0 <= sy < height - 50 * unit):
            parser.error('Scale bar must fit the selected negative space.')
        drawing.line((sx, sy, sx + length, sy), fill=ink, width=max(1, round(2 * unit * stroke_scale)))
        for distance in range(km + 1):
            tx = sx + length * distance / km
            drawing.line((tx, sy - 9 * unit, tx, sy + 5 * unit), fill=ink, width=max(1, round(2 * unit * stroke_scale)))
            text(drawing, (tx, sy + 19 * unit), str(distance), 23 * unit, ink, anchor='center')
        text(drawing, (sx + length + 29 * unit, sy + 19 * unit), 'km', 23 * unit, ink)
    for credit in layout.get('credits', []):
        px, py = credit['position'][0] * width, credit['position'][1] * height
        text(drawing, (px, py), credit['text'], 22 * unit, (61, 78, 82, 174), 'sans')

    final = Image.alpha_composite(base.convert('RGBA'), layer).convert('RGB')
    difference = ImageChops.difference(base, final)
    changed = ImageChops.lighter(ImageChops.lighter(difference.getchannel('R'), difference.getchannel('G')), difference.getchannel('B'))
    outside = layer.getchannel('A').point(lambda value: 255 if value == 0 else 0)
    if ImageChops.multiply(changed, outside).getbbox():
        raise RuntimeError('Pixels outside the independently rendered overlay were altered.')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.layer.parent.mkdir(parents=True, exist_ok=True)
    with args.layer.open('xb') as overlay:
        layer.save(overlay, format='PNG')
    with args.output.open('xb') as image:
        final.save(image, format='PNG', **({'icc_profile': profile} if profile else {}))
    print(json.dumps({'output': str(args.output), 'layer': str(args.layer), 'size': base.size,
                      'map_footprint_fraction': fw * fh, 'stroke_scale': stroke_scale, 'marker_precision': marker['precision'],
                      'geographic_roles': sorted(role for role in roles if role),
                      'photo_pixels_outside_overlay_unchanged': True, 'changed_box': difference.getbbox()}))


if __name__ == '__main__':
    main()
