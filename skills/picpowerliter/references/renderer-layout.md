# Regional atlas renderer

Run the compositor with `--source ORIGINAL --geojson CONTEXT --layout LAYOUT --output ARTWORK.png --layer OVERLAY.png`. Choose fresh output names. Pillow and NumPy are required; the renderer itself is offline and does not retrieve data or infer a place.

## Geographic input

Use a GeoJSON FeatureCollection in longitude/latitude order. Each feature has `properties.role`: `water`, `road`, `stream`, `contour`, `place`, or `peak`. Use actual regional context, with at least two applicable line/water roles for this renderer. Water uses Polygon/MultiPolygon, roads/streams/contours use line geometry, and places/peaks use Point. Properties may include:

- `osm_id`, `name`, `name:en` for verified label selection;
- `highway` for road hierarchy;
- `elevation_m` for real DEM contours, with 500 m index lines emphasized.

For contours, a small DEM window is sufficient. Public Mapzen Terrarium tiles encode elevation as `R*256 + G + B/256 - 32768` metres. Generate contours from that raster in its correct tile transform using a GIS tool or contour library; record interval and smoothing. Never synthesize decorative waves and label them terrain. Follow the provider's attribution requirements. See the provider's [format documentation](https://github.com/tilezen/joerd/blob/master/docs/formats.md) and [attribution](https://github.com/tilezen/joerd/blob/master/docs/attribution.md) when using this source.

## Layout input

Write a JSON object with these fields. All canvas positions use normalized x/y from the upper-left; geographic points use `[longitude, latitude]`. Font sizes and label offsets scale from a 3456 px-wide source.

- `bbox`: `[west, south, east, north]`, the real regional extent. The renderer preserves geographic proportions and supplies a corresponding scale bar. This is not a camera coordinate.
- `map_viewport`: `[x, y, width, height]`, the sky/water footprint. Aim for 15–25% of canvas area without covering the subject.
- `fade`: optional `left` and `bottom` fractions controlling ink dissolve. Choose the orientation/extent appropriate to the photo; adapt the alpha mask for other edge directions instead of imposing a right-sky template on every scene.
- `stroke_scale`: optional positive line-width multiplier, default `1.6`. This scales the geographic strokes, point outlines, compass and scale-bar strokes while preserving their hierarchy. Combine it with readable palette opacity, not a background wash. Judge the result at phone size rather than only at full-resolution zoom.
- `header`: `position`, small uppercase `title`, `subtitles` array, optional `local` and short `notes`. Do not fill notes with unverified coordinates or redundant technical captions.
- `place_labels`: a short array of `{osm_id, offset:[dx,dy], anchor:"left|center|right"}`. `display_en` can shorten a verified English name or give a faithful transliteration; it cannot invent a new landmark. Coordinates are looked up from that point feature. Use `offset` to resolve collisions.
- `water_label`: optional `{point:[lon,lat], en, local}` for a restrained italic water label inside the real water feature.
- `marker`: `{point:[lon,lat], precision:"approximate_area|verified_gps", caption, offset:[dx,dy]}`. Approximate captions must visibly say `Approx.`; exact camera markers require a `gps_evidence` description supported by the original source or user.
- `compass`: optional normalized `[x,y]`.
- `scale_bar`: optional `{position:[x,y], km:2}`; distance must be a positive integer and fit the negative space.
- `credits`: array of `{position:[x,y], text}`; preserve source-required attribution with a discreet readable treatment.
- `palette`: optional RGBA arrays for `water_fill`, `water`, `contour`, `index_contour`, `road`, `minor_road`, `stream`, `label`, `minor_label`. Defaults are higher-contrast muted dark/earth inks for a bright sky, with stronger shore/road opacity and quieter but visible contours. For dark photographs choose a readable pale-ink palette; do not darken the base photo. Leave the map background transparent and the water fill very faint.

The compositor uses a local metre approximation for modest regional extents, 2x map-only antialiasing and alpha fading. It preserves the source ICC profile and checks pixel identity where overlay alpha is zero. Full image dimensions and aspect ratio remain unchanged. Inspect small text and label collisions visually; code cannot decide whether a reference has been matched tastefully.
