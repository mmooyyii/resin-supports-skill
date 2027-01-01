# resin-supports-skill

Support generation for resin (MSLA) 3D printing, written to get **fewer contact points** and
**supports that are easier to cut away** than the automatic supports of a slicer.

[中文说明](README.zh-CN.md)

Works as a plain command-line tool and as a skill for [Claude Code](https://claude.com/claude-code) (see *Use as a skill* below).

![left: this tool, right: ELEGOO SatelLite](docs/compare-front.png)

Same model, same orientation. **Left (green): this tool. Right (blue): the automatic supports of ELEGOO SatelLite 1.0
with default settings.**

| | SatelLite | this tool |
|---|---|---|
| contact points | 253 | 159 |
| support volume (with the pads on the plate) | 11.0 cm³ | 6.9 cm³ |
| contacts on sideways surfaces | 21 | 0 |
| pull on the worst tip in the load check below (lower is safer) | 11.1 | 2.9 |

The picture and the numbers are from the first version. With the present, more careful defaults the same model gets
186 contact points and 10.6 cm³, and the worst tip is at 2.5.

<details><summary>Back view, and more views of this tool's result</summary>

![back](docs/compare-back.png)

| model | with supports | back | from below |
|---|---|---|---|
| ![](docs/figure-model.png) | ![](docs/figure-front.png) | ![](docs/figure-back.png) | ![](docs/figure-below.png) |

</details>

The example model is a slender figure built by a script (`supportgen example`), 14 cm tall, 22 cm³, leaned back
25°. It collects the things that are hard to support: a wide hat brim, an outstretched arm, a cloak that is open
underneath, thin legs and a long thin staff. Contact colours show how flat the surface is (red = flattest).

> **Status: experimental.** The default parameters have **not** been validated by printing.
> Fewer supports mean a higher risk of a failed print. Look at the result in the viewer and
> run an island check in your slicer before you print anything made with this tool.
>
> One figure has been printed with it so far (2026-12, 114 mm tall, leaning back 30 deg): it came out complete,
> but its sword was bent. The sword is a thin blade printed upward from its point, and it had a single contact,
> at the point. Cause: the load check works on 0.5 mm voxels, the point of the blade is thinner than one voxel,
> so the check lost the blade and never judged it. Fixed (the blade now gets 5 contacts) with a test, `blade`;
> nothing has been printed since the fix.

## What it does

Input: a closed STL in millimetres, already in print orientation, build plate at `z = 0`.
Output: an STL with the supports, statistics, and optionally data for the 3D viewer.

1. **Contact points** — the model is analysed layer by layer on a 0.25 mm voxel grid.
   - An *island* (a region that starts in mid-air) always gets a point.
   - A single layer may stick out past the layer below by `cantilever` (1.2 mm).
   - On a slope, only the part of each layer's overhang beyond what a `self_angle` (55°) slope would
     give is counted; when it adds up to `radius` (2.8 mm) a point is placed. Flat surfaces get
     points every ~2.8 mm, steeper ones fewer, surfaces steeper than 55° none.
   - A face flatter than 55° has a point within `tip_reach` (8 mm); a steep wall next to it does not count as
     support (the slope is judged over the last 2 mm of height, so small ledges and dimples are left alone).
     Without this rule the rim of a tilted hollow base went 30 mm without a point, and the print tore open.
   - Every layer needs one point per `area_per_point` (11.1 mm²) of its area at or below it, so the
     part is not pulled off its supports. Missing points are added at that height.
2. **Structure** — every contact gets a thin tip (0.4 mm at the model; 0.6 mm for the point that
   holds an island, because a whole piece of the model starts on it).
   - Tips are joined by branches (45° or steeper) to tapered vertical **trunks** standing on the plate;
     low tips get their own pillar. A branch is a beam held at one end, and the longer it is the more it gives way: where it leaves the trunk it is
     at least its length / 10 thick (2 mm at most), at the tip end it stays 1 mm; one that is too long for that
     (over 20 mm) gets a prop from lower down on the trunk, a triangle. Trunks from 15 mm up are braced to their
     neighbours, a trunk with no neighbour gets two legs from the plate; all feet are tied together by flat bars.
   - A tip that cannot reach the plate is routed around the model.
   - As a last resort a short strut stands **on the model**, but only on a well hidden spot.
   - Points in a gap too narrow to cut a support out again, deep in a hole, or whose only landing spots
     are in plain sight, are **left out and reported** — except islands, which are always held. A point that
     was only added for the peel force is placed somewhere else instead.
   - Inside a closed cavity (hollowed model) supports stay inside and stand on the cavity floor.
   - Pads and the bars between them are 0.8 mm thick and narrower at the plate, so a scraper gets under them
     and the whole base comes off in one piece.
   - Optional (`--set ribs=1`): where many points sit close together on a downward face, thin walls
     (0.8 mm) with a row of teeth every 1.6 mm replace the single tips; a wall is carried by a leg every 8 mm.
     A wall holds along a line, which helps against the lever below, and it comes off in one piece. Meant for
     faces nobody sees (the bottom of a base).
3. **Load check (lever)** — the peel force pulls where the newest layer is. Every part that hangs on supports
   is treated as rigid and the force is shared by the tips that already hold it; a tip far from where the
   force pulls gets more (a lever). Where the worst tip would hold more than the limit (in units of what
   `area_per_point` of layer area pulls), a point is added on the underside of that part, at the spot that
   unloads the worst tip most; on a small piece with no spot `radius` away from its tips the point may sit as
   close as `load_spacing` (1.5 mm). The limit depends on how many tips hold the part: `load_limit` (1.5) up to
   `load_few` (6) tips, `load_limit_many` (2.5) from `load_many` (20) tips, rising evenly in between. If one of
   few tips lets go the piece is lost; among many, its neighbours take over. All of this rests on one print
   (with a limit of 3.0 everywhere): a strand of a cloak on 2..4 tips at a load of 2.0..2.5 was lost, strands on
   1..4 tips at up to 1.4 came out well, and so did the base and the body on dozens of tips at up to 2.9.
   ELEGOO SatelLite's default supports reach 0.8 / 3.5 / 11.1 in the same check on three test models.
   `--set load_fix=0` only reports.
   A second rule is about bending: every piece that sticks out (a finger, a strand of hair, a sword held in a hand)
   is followed down to its last tip, also when it grows out of a body that is held well or stands on the plate.
   Where the pull on its newest layer bends a section below by more than `limb_reach` (6) allows, it gets a point;
   where none can be placed the report says so. The limit is a guess, not a measurement.
4. **Hollows** — reported, not solved: a hollow that opens towards the film (a bowl standing upright) with no hole at
   its lowest point sucks on the film; a cavity with no opening keeps liquid resin inside, and `--solid` fills it.
5. **Check of the result** — model + supports are cut into 0.1 mm layers once more by a separate pass that
   shares nothing with step 1: whatever would still be printed in mid-air gets a support of its own, and the
   report says how many islands are left (`supportgen check` runs the same check on any STL). Islands below
   0.1 mm3 or 0.3 mm of height get no support, but the report lists them: a slicer may show them too.

## A second comparison

An 18 cm one-piece figure (64 cm³), same orientation, again against SatelLite's automatic supports:

| | SatelLite | this tool |
|---|---|---|
| contact points | 541 | 214 |
| support volume | 40.8 cm³ | 9.3 cm³ |
| contacts on side- or up-facing surfaces | 27 | 0 |

These are geometric comparisons only. Whether the smaller number of points holds the print has not been tested.

## Install

One program, no other software needed (no Python, no Blender). With [Rust](https://rustup.rs) installed:

```sh
cargo install --git https://github.com/mmooyyii/resin-supports-skill      # or, in a clone: cargo install --path .
```

It can also be used as a Rust library (`supportgen::generate`). Tested on macOS only.

The Python version this was ported from (`*.py`, `native/`) is still in the repository for scripts that import it as a
library. It is not developed further.

## Usage

```sh
# supports for a model that is already oriented and lifted
supportgen generate model.stl -o supports.stl

# lift the model 4 mm, also write the file for the slicer (model + supports as one closed shell) and data for the viewer
supportgen generate model.stl --lift 4 -o supports.stl --solid print.stl --view out/model

# change parameters
supportgen generate model.stl --set self_angle=50 --set radius=2.5
```

`--solid` re-meshes model and supports on a 0.06 mm grid into one closed shell: this is the file for the slicer. It has no
open edges, no triangles that cross each other and no points closer than 0.01 mm, so a slicer has nothing to repair.
`--merged` only puts the model and the separate support sticks into one file; the sticks cross each other and
the model. ELEGOO SatelLite offers to repair such a file (104 intersections on one figure), and in the repaired
file supports were detected as islands, so do not slice that one.
In the slicer, set Z to 0 and switch automatic lifting off: the file already has its lift and feet, and lifted
by another 3 mm the whole foot is reported as one island.

### Starting from a glb

A glb from a model generator (Tripo etc.) is usually not ready: wrong size, not always one closed
solid, not oriented. `supportgen prepare` does all of that in one step:

```sh
# scale to 150 mm, make it one solid, lean it back 30 degrees, lift it 4 mm
supportgen prepare figure.glb figure.stl --height 150 --lean 30 --lift 4
```

It prints the model's "up" direction; pass it to `supportgen generate --up` so the viewer can tell whether a
contact sits on a downward or a sideways surface.

### Try the demo

```sh
supportgen example examples/figure.stl              # builds examples/figure.stl (the figure above, no download)
supportgen generate examples/figure.stl -o examples/figure-supports.stl --view examples/figure --up 0,0.4226,0.9063
python3 -m http.server 8000                        # then open http://127.0.0.1:8000/viewer.html?data=examples/figure
```

A second example, a real-world model: the Garden Gnome from [Poly Haven](https://polyhaven.com/a/garden_gnome) (CC0).

```sh
U=https://dl.polyhaven.org/file/ph-assets/Models/gltf/1k/garden_gnome
curl -fLO $U/garden_gnome_1k.gltf -fLO $U/garden_gnome.bin
supportgen prepare garden_gnome_1k.gltf gnome.stl --height 80 --lean 20 --lift 4
```

### Viewer

`viewer.html?data=<prefix>` shows the model, the supports and the contact points (coloured by the
slope of the surface; magenta = left out, cyan = strut standing on the model) with all statistics.
It needs a local web server because browsers do not load files from `file://`.

### Compare with ELEGOO SatelLite

Add supports in SatelLite, use *export model and supports* to get one STL, then:

```sh
supportgen compare export.stl --view out/compare      # viewer shows both side by side
```

### All commands

`supportgen <command> --help` lists the options.

| command | purpose |
|---|---|
| `generate` | supports for an oriented STL |
| `prepare` | scale, solidify, orient and lift a glb / gltf / stl |
| `orient` | search the print orientation: 1500 up directions scored with quick estimates (supported area, how much of it is visible, support height, islands, largest layer), local steps of 4 / 2 / 1 deg around the best, then the full run on the top 3; needs `--up` and `--front` of the standing model |
| `sweep` | run the algorithm for a grid of orientations (turn × lean) and list contacts / volume |
| `check` | independent check of any model + supports STL: lists what would be printed in mid-air |
| `compare` | compare with an export from ELEGOO SatelLite |
| `models` | one summary line per model for a list of STL files |
| `example` | write the figure above |

## Use as a skill

Clone the repository into your skills folder; Claude then follows `SKILL.md` when you ask it to add
supports to a model:

```sh
git clone https://github.com/mmooyyii/resin-supports-skill ~/.claude/skills/resin-supports
```

## Parameters

All in `src/params.rs`; change them with `--set name=value`. The ones that matter most:

| name | default | meaning |
|---|---|---|
| `self_angle` | 55° | surfaces steeper than this (from horizontal) need no points of their own |
| `cantilever` | 1.2 mm | how far one layer may stick out past the layer below |
| `radius` | 2.8 mm | distance a contact point holds; spacing on flat surfaces |
| `tip_reach` | 8 mm | farthest a face flatter than `self_angle` may be from its nearest contact |
| `area_per_point` | 11.1 mm² | layer area one contact can hold against the peel force |
| `tip_d` | 0.4 mm | contact diameter |
| `island_tip_d` | 0.6 mm | contact diameter of the point that holds an island |
| `load_limit` / `load_limit_many` | 1.5 / 2.5 | accepted pull on the worst tip, in units of `area_per_point`: for a part on up to 6 / at least 20 tips |
| `load_spacing` | 1.5 mm | how close to a tip a point added for the load may sit on a small piece |
| `branch_slender` / `branch_d_max` | 10 / 2 mm | a branch is at least length / 10 thick where it leaves the trunk, 2 mm at most |
| `brace_min_h` | 15 mm | trunks from this height on are braced (or get legs) |
| `slender_reach` | 6 | how many times its thickness a piece hanging on its own tips may reach past its nearest tip |
| `limb_reach` | 6 | the same for a piece that grows out of the rest of the part |
| `trunk_d` / `trunk_top_d` | 3 / 2 mm | trunk diameter at the bottom / top |
| `gap_min` | 4 mm | gaps narrower than this get no removable supports |
| `land_exposure_max` | 0.25 | how hidden a spot must be before a strut may stand on it |

`self_angle` and `area_per_point` are taken from PrusaSlicer's SLA defaults; none of the values
has been measured on a specific printer or resin. They need a calibration print.

## Tests

```sh
cargo test --release
```

Twenty-five tests with models built from simple shapes: a cube on the plate needs nothing, a 1 mm ledge needs
nothing but a 6 mm shelf does, a pin hanging in mid-air must be held, supports inside a closed box
must stand on its floor and not leave through the drain hole, and so on. Every test also checks
that nothing touches the model, nothing is left without a route, every island is held and the
peel-force rule is met.

## Known limits

- Not validated by printing. Parameters are guesses backed by PrusaSlicer's defaults.
- Contacts are not yet moved towards less visible surfaces (only struts standing on the model are).
- Left-out points are real unsupported overhangs; check them.
- Moving the model by a tenth of a millimetre changes the result a little (figure above: 187 to 201 contacts), because it is
  sampled on a grid. On thin strands a warning can appear or go away that way.
- Binary STL only. One part per file.
- Branches go straight from the trunk to each tip; they are not merged into sub-branches yet.

## Acknowledgements

The layer-by-layer island / overhang analysis and the peel-force rule follow ideas used in
[PrusaSlicer](https://github.com/prusa3d/PrusaSlicer)'s SLA support generator; no code was taken
from it. The viewer uses [three.js](https://threejs.org/).

## License

[MIT](LICENSE). The Garden Gnome used in the example is CC0 from Poly Haven; it is not part of this repository.
