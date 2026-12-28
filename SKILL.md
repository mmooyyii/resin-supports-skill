---
name: resin-supports
description: Generate supports for resin (MSLA / SLA / DLP) 3D prints from an oriented STL - fewer contact points than a slicer's automatic supports and a trunk-and-branch structure that is easy to cut away. Use when the user asks to add, generate, reduce or compare supports for a resin print, to check how many supports a print orientation needs, or to compare against ELEGOO SatelLite's auto supports. 也适用于：给树脂/光固化打印的模型加支撑、减少支撑、支撑太多不好拆、比较摆放角度。
---

# Resin supports

`supportgen generate` (a Rust program, source in this folder) takes a closed STL (millimetres, already in print orientation, build
plate at z = 0) and writes the supports as a second STL plus statistics.

**It is experimental.** One figure has been printed with it so far (2026-12, 114 mm, leaning back 30 deg):
it came off the plate complete, but its sword, a thin blade printed upward from its point, had a single
contact and came out bent. The cause (the load check lost the blade at its sub-voxel tip) is fixed and has
a test; the fix itself has not been printed yet. The default parameters are still not validated. Always tell the
user this, and never present the result as safe to print without their own check.

## Before running

1. **The program**: check with `supportgen --version`. If it is missing, run `cargo install --path .` in this folder
   (needs [Rust](https://rustup.rs); ask before installing Rust itself). `supportgen <command> --help` lists all options.
2. **The model**: binary STL, one closed part, in millimetres, already rotated the way it will be
   printed. `generate` does not choose the orientation (`supportgen orient` searches one). If the model is not lifted above the plate,
   pass `--lift 3` to `--lift 5` (or `--lift 0` when it should stand directly on the plate).
   If the user only has a `.glb` / `.gltf` (from Tripo or another generator), or the model is not a
   closed solid, prepare it first - this scales, solidifies, leans back and lifts it:
   `supportgen prepare figure.glb figure.stl --height 150 --lean 30 --lift 4`
   Ask the user for the height and the lean angle; do not pick an orientation silently.
3. Ask the user which way is "up" on the standing model if they want contacts labelled by where
   they sit (`--up x,y,z` in print coordinates); it only affects labels in the viewer.

## Run

```sh
supportgen generate model.stl -o supports.stl --solid model-print.stl --view out/model
```

- `-o` supports only; `--solid` model and supports as **one closed shell** (re-meshed at 0.06 mm): this is the
  file for the slicer; `--view PREFIX` writes `PREFIX.glb` / `PREFIX.json` for `viewer.html`.
- Do not give the slicer the `--merged` file: there the supports are separate sticks that cross each other,
  ELEGOO SatelLite offers to "repair" it (104 intersections on one figure) and the repaired file showed
  supports as islands.
- Takes a few seconds; `--solid` on a big figure adds 5 to 20 seconds.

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
load check          worst tip pulled with 1.5 x area_per_point at [...], 0 layer(s) over 1.5, 18 point(s) added
check of the result 0 island(s) left in model + supports
```

Report these to the user in plain words, and always point out:

- **left out** > 0: these are real overhangs that got no support (in a slit too narrow to cut a
  support out again, or where a strut could only stand on a visible surface). The user must look at
  them (large magenta dots in the viewer) and decide.
- **check of the result** > 0: parts that would still be printed in mid-air (listed with position
  and size). This must be 0 before printing; `supportgen check print.stl` repeats the check on a file.
- **load check** with layers over the limit: the lever could not be brought down there (usually no
  downward-facing surface to put a point on, e.g. a leg standing at an angle). Tell the user where, and
  that the limit 1.5 is not measured on their printer (ELEGOO SatelLite's own supports reach 0.8 to 11 in this check).
- **standing on model** > 0: struts that stand on the model itself (cyan dots); they leave a mark
  where they stand, chosen to be well hidden.
- **without a route** or **points missing for the peel force** > 0: the result is not usable as is.
- **part(s) not checked: no tip was found holding them**: the load check could not follow a piece from its
  tip (a very thin, leaning end). That piece was not judged at all; look at it in the viewer and add points by
  hand or lower `load_voxel`. This must not be ignored: it is how a figure's sword ended up on a single tip.
- **slender pieces**: how far a piece that hangs on its own tips reaches sideways past its nearest tip,
  compared with `slender_reach` x its thickness; above 1.0 after the run means a point could not be placed.
- **pieces that stick out** with a WARNING: a finger, a strand or a blade that may bend and has no room for a point.
  Give the position; the user can add a support by hand or turn the model.
- **WARNING suction cup**: a hollow open towards the film (upwards in the slicer) without a hole at its lowest point.
  It needs a drain hole there or another orientation. **WARNING closed cavity**: needs a hole, or accept it solid.
- **tips ... run close along the model**: harder to remove there, no danger to the print.
- In the slicer: put the file on the plate at **Z = 0** and switch automatic lifting off (the file already has
  its own lift and feet). SatelLite lifted an imported file by 3 mm, and then reported the whole foot as one
  island. Then run the slicer's own island detection as a second check.

## Show it

```sh
python3 -m http.server 8000      # in this folder
# open http://127.0.0.1:8000/viewer.html?data=out/model
```

Contacts are coloured by the slope of the surface they touch (red = flattest).

## Changing the result

Parameters are in `src/params.rs`; override with `--set name=value`.

| the user wants | change |
|---|---|
| fewer points on slopes | lower `self_angle` (default 55; 45 is aggressive) |
| more points / safer | raise `self_angle`, lower `tip_reach` (8: more points on large slanted faces), `radius` (2.8), `cantilever` (1.2), `load_limit` (1.5, parts on few tips) or `load_limit_many` (2.5, parts on many tips) |
| stiffer structure | lower `branch_slender` (10: a branch is length / 10 thick at the trunk), raise `branch_d_max` (2), lower `brace_min_h` (15) |
| smaller marks | lower `tip_d` (0.4) or `island_tip_d` (0.6) - weaker hold |
| the less careful defaults used before the first print | `--set load_limit=3 --set load_limit_many=3 --set island_tip_d=0.4 --set branch_slender=99 --set brace_min_h=40` |
| stronger hold | lower `area_per_point` (11.1 mm2 of layer area per contact) |
| thinner / thicker trunks | `trunk_d` (3), `trunk_top_d` (2) |
| never stand on the model | `--set land_exposure_max=0` (more points get left out) |
| more / fewer points along thin leaning pieces | lower / raise `slender_reach` and `limb_reach` (6 x thickness) |

Do not tune parameters to hit a number the user did not ask for; fewer supports means more risk.

## Other commands

- `supportgen prepare src out.stl --height H --lean A --lift L` - see above; prints the `--up` vector.
- `supportgen orient model.stl --up x,y,z --front x,y,z` - searches the print orientation and compares the best three
  with the model standing straight up. Show the table to the user and let them choose.
- `supportgen compare export.stl --view PREFIX` - compare with ELEGOO SatelLite: the user adds
  supports there and uses "export model and supports"; the viewer then shows both side by side.
- `supportgen sweep model.stl --up x,y,z` - contacts and volume for a grid of orientations.
- `supportgen models name=path[:lift] ...` - one summary line per model.
- `supportgen check print.stl` - lists what would be printed in mid-air.
- `supportgen example figure.stl` - a slender made-up figure to try things on.
- `cargo test --release` - synthetic models with known answers. Run it after any change to `src/`; all must pass.

The `*.py` files and `native/` are the old Python version, kept for scripts that import it. Do not use them for new work.
