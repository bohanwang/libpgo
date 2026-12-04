# IPC Examples

This directory contains runnable examples for `runIPCSim`, along with the per-case animation configs used by `convertAnimation`.

The current examples are meant to cover the three IPC entry points that exist in this repo today, and the conversion of their dumped frame sequences into Alembic caches:

1. shell self-contact IPC
2. tetrahedral volume unified IPC
3. cubic volume unified IPC

## Quick Start

Build the tools:

```bash
cmake --preset base_no_mkl
cmake --build build/base_no_mkl --target runIPCSim convertAnimation
```

Use a release build: a debug build (`base_no_mkl_debug`) also works, but runs these cases about 27 times slower.

Run the shipped cases from the repo root:

```bash
build/base_no_mkl/bin/runIPCSim examples/ipc/shell/shell-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/tet/box-hang/box-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/tet/box-squash/box-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-hang/box-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-squash/box-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-with-sphere/box-ipc.json
```

Convert the dumped frames into Alembic:

```bash
build/base_no_mkl/bin/convertAnimation examples/ipc/shell/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-squash/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-squash/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json
```

The JSON configs use paths relative to the config file, so they can be launched from the repo root without first changing into the case directory.

`runIPCSim` starts at frame 0 and overwrites the frames in the output folder, leaving other files there alone, unless the config sets `"restart-from-u": true`, in which case it resumes from the latest saved `deformNNNN.u` that is not older than a lower frame's (an older one was left by a longer earlier run). Besides a `retNNNN.obj` surface every `dump-interval` steps, it writes a `deformNNNN.u` state file for every step.

## What Each Case Contains

The directory currently ships six runnable IPC inputs:

- `examples/ipc/shell/shell-ipc.json`
- `examples/ipc/tet/box-hang/box-ipc.json`
- `examples/ipc/tet/box-squash/box-ipc.json`
- `examples/ipc/cubic/box-hang/box-ipc.json`
- `examples/ipc/cubic/box-squash/box-ipc.json`
- `examples/ipc/cubic/box-with-sphere/box-ipc.json`

The shell case lives directly under `examples/ipc/shell/`. The volume cases currently live under:

- `examples/ipc/tet/box-hang/`
- `examples/ipc/tet/box-squash/`
- `examples/ipc/cubic/box-hang/`
- `examples/ipc/cubic/box-squash/`
- `examples/ipc/cubic/box-with-sphere/`

The volume cases each contain:

- the display surface mesh: `box.obj` (`box-with-sphere.obj` in `cubic/box-with-sphere`)
- the volumetric mesh: `box.veg` (`box-with-sphere.veg` in `cubic/box-with-sphere`)
- the fixed-vertex lists: `box-fixed.txt` in the `box-hang` cases, `box-zmin-fixed.txt` and `box-zmax-push.txt` in the `box-squash` cases, none in `cubic/box-with-sphere`
- the `runIPCSim` config: `box-ipc.json`
- the `convertAnimation` config: `anim.json`

The shell case contains:

- the display mesh: `shell.obj`
- the fixed-vertex lists: `shell-fixed0.txt`, used by `shell-ipc.json`, and `shell-fixed.txt`
- the `runIPCSim` config: `shell-ipc.json`
- the `convertAnimation` config: `anim.json`

No outputs or `.abc` files are committed; running the cases and `convertAnimation` creates them.

Current config convention:

- shell uses `surface-mesh` together with `elastic-material = koiter-stvk`
- tet uses `tet-mesh` together with `surface-mesh`
- cubic uses `cubic-mesh` together with `surface-mesh`
- tet and cubic provide explicit `ipc-dhat` and `ipc-kappa`
- floor-enabled cases additionally provide `use-floor`, `floor-axis`, `floor-height`, and `floor-kappa`
- shell currently uses `ipc-heuristic: true`
- in tet and cubic, `fixed-vertices` refers to volume simulation vertex indices, not surface vertex indices

## Case Guide

### `shell`

Existing shell self-contact IPC example. This is the legacy shell-only setup under `examples/ipc`: the sheet hangs from the 14 top-edge vertices in `shell-fixed0.txt` for the whole run (`runShellSim` on `examples/shell` releases them after half the steps). Its 10000 steps take about half an hour or more in a release build.

![shell](shell/shell.gif)

- files: `shell.obj`, `shell-fixed0.txt`, `shell-ipc.json`, `anim.json`
- material: `koiter-stvk` with the plane-stress law, fixed in `runIPCSim`: thickness 3 mm, membrane `E` ≈ 4.76 MPa, bending `E_b` ≈ 1.19 MPa, Poisson's ratio 2/3 for both (what the example was tuned with as `E = 1 MPa`, `nu = 0.4` before the law took plane-stress constants on the Green strain; see the release notes)
- IPC params: shell heuristic via `ipc-heuristic: true` (`ipc-dhat` = 1e-3 of the bounding-box diagonal, `ipc-kappa` = `h E (1 + 2 nu) / (4 (1 + nu)^2)` = 3000)
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/shell/shell-ipc.json`
- output: `examples/ipc/shell/ret-shell-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/shell/anim.json`
- Alembic output: `examples/ipc/shell/shell-ipc.abc`

### `tet/box-hang`

Minimal tetrahedral unified IPC hanging-box case. This is the compact tet sanity check for the `runIPCSim` volume path: it holds the one corner vertex listed in `box-fixed.txt` through a soft attachment, so the box swings around that corner, uses `stable-neo`, and writes a display-surface OBJ sequence through the embedded IPC mapping.

![tet/box-hang](tet/box-hang/box-hang.gif)

- files: `box.obj`, `box.veg`, `box-fixed.txt`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- config note: `fixed-vertices` means tet simulation vertex indices
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/tet/box-hang/box-ipc.json`
- output: `examples/ipc/tet/box-hang/ret-box-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-hang/anim.json`
- Alembic output: `examples/ipc/tet/box-hang/box-hang-ipc-tet.abc`

### `tet/box-squash`

Tet unified IPC squash case with the material max-step limiter enabled. This setup is intentionally not contact-rich: it holds one full tet volume face and pulls the opposite face by `-2.55` along the volume mesh `z` axis, about five times the box depth, both through soft attachments with `coeff = 1e5`. In current runs the limiter never shortens a step (the max-step summary reports `materialClampCount=0` on all 200 steps), so this case checks that unified IPC runs with `enable-material-max-step = true`, not the clamp itself; the `runSim` case `examples/cubic/box-squash` does exercise it. Newton does not reach its tolerance on most steps.

![tet/box-squash](tet/box-squash/box-squash.gif)

Red dots: the held face; blue dots: the pulled face.

- files: `box.obj`, `box.veg`, `box-zmin-fixed.txt`, `box-zmax-push.txt`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- config note: `fixed-vertices` means tet simulation vertex indices
- config note: `enable-material-max-step = true`
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/tet/box-squash/box-ipc.json`
- output: `examples/ipc/tet/box-squash/ret-box-squash-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-squash/anim.json`

### `cubic/box-hang`

Minimal cubic unified IPC hanging-box case. This case mirrors the tet setup, but drives contact and output from a cubic volumetric simulation mesh. Its `box-fixed.txt` holds a different bottom corner from the tet case.

![cubic/box-hang](cubic/box-hang/box-hang.gif)

- files: `box.obj`, `box.veg`, `box-fixed.txt`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- config note: `fixed-vertices` means cubic volume simulation vertex indices
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-hang/box-ipc.json`
- output: `examples/ipc/cubic/box-hang/ret-box-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-hang/anim.json`
- Alembic output: `examples/ipc/cubic/box-hang/box-hang-ipc-cubic.abc`

### `cubic/box-squash`

Cubic unified IPC squash case with the material max-step limiter enabled. This mirrors the tet squash setup, but drives the embedded IPC path from a cubic volume mesh. As in the tet case, the limiter never shortens a step in current runs (`materialClampCount=0` on all 200 steps), and Newton does not reach its tolerance on most steps. The box buckles at around frame 110; the direction it buckles in is a symmetric choice that small numerical differences can flip.

![cubic/box-squash](cubic/box-squash/box-squash.gif)

- files: `box.obj`, `box.veg`, `box-zmin-fixed.txt`, `box-zmax-push.txt`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- config note: `fixed-vertices` means cubic volume simulation vertex indices
- config note: `enable-material-max-step = true`
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-squash/box-ipc.json`
- output: `examples/ipc/cubic/box-squash/ret-box-squash-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-squash/anim.json`

### `cubic/box-with-sphere`

Cubic unified IPC floor-contact example migrated from `examples/cubic/box-with-sphere-xlite`. This case removes the legacy external obstacle mesh and replaces it with the mapped-surface floor penalty path in `runIPCSim`.

![cubic/box-with-sphere](cubic/box-with-sphere/box-with-sphere.gif)

- files: `box-with-sphere.obj`, `box-with-sphere.veg`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- floor params: `use-floor = true`, `floor-axis = y`, `floor-height = -1.0`, `floor-kappa = 1000.0`; the floor is a penalty, so the surface dips below `floor-height` (by up to about `0.15` in a full run)
- config note: restores the source-case gravity direction with `g = [0, -9.81, 0]`
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-with-sphere/box-ipc.json`
- output: `examples/ipc/cubic/box-with-sphere/ret-box-with-sphere-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json`
- Alembic output: `examples/ipc/cubic/box-with-sphere/box-with-sphere-ipc-cubic.abc`

## Rebuilding Animation Outputs

After `runIPCSim` dumps the OBJ sequence, use the per-case animation config to convert it:

```bash
build/base_no_mkl/bin/convertAnimation examples/ipc/shell/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-squash/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-squash/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json
```

If the optional output path is omitted, `convertAnimation` writes the `.abc` file next to the animation config and uses the mesh `name` field from that config as the output filename stem.
