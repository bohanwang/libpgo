# IPC Examples

This directory contains runnable examples for `runIPCSim`, along with the per-case animation configs used by `convertAnimation`.

`runIPCSim` handles all contact with IPC (Incremental Potential Contact): a barrier keeps surfaces a small distance apart, and Newton steps are shortened so that no part of a surface passes through another. The `runSim` examples elsewhere in `examples/` use penalty contact instead, which lets surfaces sink into obstacles and into each other a little; `runShellSim` (`examples/shell`) uses IPC within the sheet and penalty contact against obstacles. `runIPCSim` takes no obstacle meshes and has no friction; its only ground is an optional floor plane. Its configs take their own keys, which is why these examples have a folder of their own. See [Simulation tools](../../README.md#simulation-tools) in the top-level README.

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
build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-hang/box-ipc.json
build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-with-sphere/box-ipc.json
```

Convert the dumped frames into Alembic:

```bash
build/base_no_mkl/bin/convertAnimation examples/ipc/shell/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json
```

The JSON configs use paths relative to the config file, so they can be launched from the repo root without first changing into the case directory.

`runIPCSim` starts at frame 0 and overwrites the frames in the output folder, leaving other files there alone, unless the config sets `"restart-from-u": true`, in which case it resumes from the latest saved `deformNNNN.u` that is not older than a lower frame's (an older one was left by a longer earlier run). Besides a `retNNNN.obj` surface every `dump-interval` steps, it writes a `deformNNNN.u` state file for every step.

## What Each Case Contains

The directory currently ships four runnable IPC inputs:

- `examples/ipc/shell/shell-ipc.json`
- `examples/ipc/tet/box-hang/box-ipc.json`
- `examples/ipc/cubic/box-hang/box-ipc.json`
- `examples/ipc/cubic/box-with-sphere/box-ipc.json`

The shell case lives directly under `examples/ipc/shell/`. The volume cases currently live under:

- `examples/ipc/tet/box-hang/`
- `examples/ipc/cubic/box-hang/`
- `examples/ipc/cubic/box-with-sphere/`

The volume cases each contain:

- the display surface mesh: `box.obj` (`box-with-sphere.obj` in `cubic/box-with-sphere`)
- the volumetric mesh: `box.veg` (`box-with-sphere.veg` in `cubic/box-with-sphere`)
- the fixed-vertex list: `box-fixed.txt` in the `box-hang` cases, none in `cubic/box-with-sphere`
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

Existing shell self-contact IPC example. This is the legacy shell-only setup under `examples/ipc`: the sheet hangs from the left 14 of its 33 top-edge vertices, listed in `shell-fixed0.txt`, for the whole run (`runShellSim` on `examples/shell` releases them after half the steps). Its 10000 steps take about 17 minutes on 16 threads in a release build.

![shell](shell/shell.gif)

- files: `shell.obj`, `shell-fixed0.txt`, `shell-ipc.json`, `anim.json`
- material: `koiter-stvk` with the plane-stress law, fixed in `runIPCSim`: thickness 3 mm, membrane `E` ≈ 4.76 MPa, bending `E_b` ≈ 1.19 MPa, Poisson's ratio 2/3 for both (what the example was tuned with as `E = 1 MPa`, `nu = 0.4` before the law took plane-stress constants on the Green strain; see the release notes)
- mass: `shell-areal-density` = 3.3 kg/m², a 3 mm rubber sheet (without the key it is 100)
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

### `cubic/box-with-sphere`

Cubic unified IPC floor-contact example: a soft slab and a sphere, on a coarse cubic mesh (`80` cubes, `174` vertices), drop onto the floor plane `y = -1`. The floor is the mapped-surface floor penalty in `runIPCSim`, not an obstacle mesh.

![cubic/box-with-sphere](cubic/box-with-sphere/box-with-sphere.gif)

- files: `box-with-sphere.obj`, `box-with-sphere.veg`, `box-ipc.json`, `anim.json`
- material: `stable-neo`
- IPC params: explicit `ipc-dhat = 0.002`, `ipc-kappa = 3000.0`
- floor params: `use-floor = true`, `floor-axis = y`, `floor-height = -1.0`, `floor-kappa = 1000.0`; the floor is a penalty, so the surface dips below `floor-height` (by up to about `0.15` in a full run)
- gravity: `g = [0, -9.81, 0]`
- run: `build/base_no_mkl/bin/runIPCSim examples/ipc/cubic/box-with-sphere/box-ipc.json`
- output: `examples/ipc/cubic/box-with-sphere/ret-box-with-sphere-ipc/`
- animation: `build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json`
- Alembic output: `examples/ipc/cubic/box-with-sphere/box-with-sphere-ipc-cubic.abc`

## Rebuilding Animation Outputs

After `runIPCSim` dumps the OBJ sequence, use the per-case animation config to convert it:

```bash
build/base_no_mkl/bin/convertAnimation examples/ipc/shell/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/tet/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-hang/anim.json
build/base_no_mkl/bin/convertAnimation examples/ipc/cubic/box-with-sphere/anim.json
```

If the optional output path is omitted, `convertAnimation` writes the `.abc` file next to the animation config and uses the mesh `name` field from that config as the output filename stem.
