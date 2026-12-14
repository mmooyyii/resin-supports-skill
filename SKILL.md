---
name: resin-supports
description: Generate supports for resin (MSLA / SLA / DLP) 3D prints from an oriented STL - fewer contact points than a slicer's automatic supports and a trunk-and-branch structure that is easy to cut away. Use when the user asks to add, generate, reduce or compare supports for a resin print, to check how many supports a print orientation needs, or to compare against ELEGOO SatelLite's auto supports. 也适用于：给树脂/光固化打印的模型加支撑、减少支撑、支撑太多不好拆、比较摆放角度。
---

# Resin supports

`supportgen.py` in this folder takes a closed STL (millimetres, already in print orientation, build
plate at z = 0) and writes the supports as a second STL plus statistics.

**It is experimental: the default parameters have not been validated by printing.** Always tell the
user this, and never present the result as safe to print without their own check.

## Before running

1. **Python**: needs `numpy` and `pyopenvdb`. Use Blender's bundled Python; Blender is not started.
   - macOS: `/Applications/Blender.app/Contents/Resources/<version>/python/bin/python3.*`
   - Windows: `<Blender>\<version>\python\bin\python.exe`, Linux: `<blender>/<version>/python/bin/python3.*`
   - Check with: `"$PY" -c "import numpy, openvdb"`.
2. **The model**: binary STL, one closed part, in millimetres, already rotated the way it will be
   printed. The tool does not choose the orientation. If the model is not lifted above the plate,
   pass `--lift 3` to `--lift 5` (or `--lift 0` when it should stand directly on the plate).
   If the user only has a `.glb` / `.gltf` (from Tripo or another generator), or the model is not a
   closed solid, prepare it first - this scales, solidifies, leans back and lifts it:
   `"$PY" prepare_model.py figure.glb figure.stl --height 150 --lean 30 --lift 4`
   Ask the user for the height and the lean angle; do not pick an orientation silently.
3. Ask the user which way is "up" on the standing model if they want contacts labelled by where
   they sit (`--up x,y,z` in print coordinates); it only affects labels in the viewer.

## Run

```sh
"$PY" supportgen.py model.stl -o supports.stl --merged model-with-supports.stl --view out/model
```

- `-o` supports only; `--merged` model and supports in one STL for the slicer; `--view PREFIX` writes
  `PREFIX.glb` / `PREFIX.json` for `viewer.html`.
- Takes a few seconds to about half a minute for a 2-million-triangle figure.

## Read the report and tell the user

The tool prints something like:

```
contact points      214  (islands 21, added for the peel force 36)
structure           16 trunks, 24 single pillars, 16 braces
standing on model   0
left out            3  (gap too narrow 3, deep in a hole 0, only visible landing spots 0)
without a route     0
support volume      9.3 cm3  (...)
largest layer       913 mm2,  points missing for the peel force: 0
load check          worst tip pulled with 3.0 x area_per_point at [...], 0 layer(s) over 3.0, 18 point(s) added
check of the result 0 island(s) left in model + supports
```

Report these to the user in plain words, and always point out:

- **left out** > 0: these are real overhangs that got no support (in a slit too narrow to cut a
  support out again, or where a strut could only stand on a visible surface). The user must look at
  them (large magenta dots in the viewer) and decide.
- **check of the result** > 0: parts that would still be printed in mid-air (listed with position
  and size). This must be 0 before printing; `check_islands.py merged.stl` repeats the check on a file.
- **load check** with layers over the limit: the lever could not be brought down there (usually no
  downward-facing surface to put a point on, e.g. a leg standing at an angle). Tell the user where, and
  that the limit 3.0 is chosen against ELEGOO SatelLite, not measured on their printer.
- **standing on model** > 0: struts that stand on the model itself (cyan dots); they leave a mark
  where they stand, chosen to be well hidden.
- **without a route** or **points missing for the peel force** > 0: the result is not usable as is.
- Before printing: run the slicer's own island detection on the merged file as a second check.

## Show it

```sh
python3 -m http.server 8000      # in this folder
# open http://127.0.0.1:8000/viewer.html?data=out/model
```

Contacts are coloured by the slope of the surface they touch (red = flattest).

## Changing the result

Parameters are in `class Params` at the top of `supportgen.py`; override with `--set name=value`.

| the user wants | change |
|---|---|
| fewer points on slopes | lower `self_angle` (default 55; 45 is aggressive) |
| more points / safer | raise `self_angle`, lower `radius` (2.8) or `cantilever` (1.2) |
| smaller marks | lower `tip_d` (0.4) - weaker hold |
| stronger hold | lower `area_per_point` (11.1 mm2 of layer area per contact) |
| thinner / thicker trunks | `trunk_d` (3), `trunk_top_d` (2) |
| never stand on the model | `--set land_exposure_max=0` (more points get left out) |

Do not tune parameters to hit a number the user did not ask for; fewer supports means more risk.

## Other scripts

- `prepare_model.py src out.stl --height H --lean A --lift L` - see above; prints the `--up` vector.
- `compare_satellite.py export.stl --view PREFIX` - compare with ELEGOO SatelLite: the user adds
  supports there and uses "export model and supports"; the viewer then shows both side by side.
- `orient_sweep.py model.stl --up x,y,z` - contacts and volume for a grid of orientations.
- `run_models.py name=path[:lift] ...` - one summary line per model.
- `test_supportgen.py` - 13 synthetic models with known answers. Run it after any change to
  `supportgen.py`; all must pass.
- `examples/make_figure.py` - builds `examples/figure.stl`, a slender made-up figure, to try things on (no download).
- `examples/make_gnome.py` - downloads a CC0 model and builds `examples/gnome.stl`.
