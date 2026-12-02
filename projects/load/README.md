# Force-controlled top-face loading

`runLoad` measures how a finite shell deforms under a prescribed total force. The [Schwarz P 20×3×20 preset](config/schwarz_p_20x3x20.json) clamps the bottom vertices, distributes a downward force across the top vertices and solves for their displacement and the bottom support reaction. For moving rigid plates and a prescribed gap, see the [plate compression project](../compression/README.md).

## What the Schwarz P case measures

The runner selects faces from the scaled rest mesh along the configured axis. Here the axis is y. All three displacement components are fixed at vertices within `1e-8` of the minimum y. Vertices within `1e-8` of the maximum y receive equal forces along negative y and can move independently.

- The mesh has 2,449,080 vertices and 4,867,200 triangles, with 15,600 vertices on each selected face. The total force reaches 25%, 50%, 75% and 100% of `45523079.612554915` over four static solves. At full load each top vertex carries about `−2918.15` along y.
- Each increment starts from the previous equilibrium. The potential combines shell energy, self IPC and external work `−f·u`. The solver uses 64 TBB threads, a Newton budget of 1500 per increment and a free-force tolerance of `1e-5`.
- The shell and contact settings match the Neovius compression preset. The native `koiter-stvk` fields correspond to `E = 1e6`, `ν = 0.35` and thickness `0.06`. Self IPC uses `ipc-dhat = 0.008` and `ipc-kappa = 1.2e4`.

The undeformed cell, load axis and total force come from the fit_micro_design experiment `output/design/ring_baseline20`. That baseline weights vertex forces by tributary area and uses a neo-Hookean membrane with `E = 1e8` and Koiter bending. Those choices affect the displacement field.

## Project-specific JSON fields

The only project-specific addition to the generic IPC JSON is the required top-level `load` object. Mesh, shell material, self IPC, Newton settings, threads and output keep their usual top-level fields.

```json
{
  "load": { "axis": "y", "total-force": 45523079.612554915, "load-steps": 4 }
}
```

| Field inside `load` | Accepted value | Meaning |
|---|---|---|
| `axis` | Required string, `x`, `y` or `z` | Selects the two faces of the scaled rest mesh. The minimum-coordinate face is clamped in all three components. The maximum-coordinate face receives forces along the negative axis. |
| `total-force` | Required finite number ≥ 0 | Final force magnitude summed over the entire loaded face. If `N` vertices are selected, each receives axial force `−total-force / N` at full load. |
| `load-steps` | Required positive integer | Number of equal force increments. At increment `i` (starting at 1), the total applied axial force is `−total-force × i / load-steps`. A value of 1 applies full load in one solve. |

Use a static CPU shell at rest, zero gravity, frictionless self IPC and no external IPC objects. Omit `load-vertices`. Omit `fixed-vertices` or supply an empty array. The runner selects both vertex sets from `load.axis`.

## Run the example

From the repository root, put the [public Schwarz P mesh archive](https://drive.google.com/file/d/1iEzCbFBDCfG8WLCmji0u_5fajlM5n4Fg/view) in `projects/load/meshes/` and extract it. The config reads the resulting OBJ. Install dependencies as described in the [source build guide](../../docs/guide/build/build-from-source.md).

```sh
xz -dk projects/load/meshes/schwarz_p_20x3x20.obj.xz
cmake -S . -B build/material -DCMAKE_BUILD_TYPE=Release \
  -DPGO_ENABLE_FULL=ON -DPGO_BUILD_SUBPROJECTS=ON \
  -DPGO_ENABLE_ALEMBIC=ON -DPGO_BUILD_TESTS=ON
cmake --build build/material --target runLoad exportLoadABC
build/material/bin/runLoad projects/load/config/schwarz_p_20x3x20.json
```

The JSON resolves `surface-mesh` and `output` relative to the config file. This preset writes under `build/load/schwarz_p_20x3x20/`.

<details>
<summary>Generate the same OBJ with a sibling fit_micro checkout</summary>

Run from the libpgo repository root with the fit_micro mesh assets installed.

```sh
../fit_micro/.venv/bin/python - <<'PY'
from pathlib import Path
from fit_micro.mesh.io import load_periodic_cell
from fit_micro.mesh.tile import tile_mesh
from litepgo.mesh import write_obj

cell = load_periodic_cell(Path("../fit_micro/assets/tpms/schwarz_p.npz"), tolerance=1e-6)
mesh = tile_mesh(cell, repeats=(20, 3, 20), tolerance=1e-6)
write_obj(Path("projects/load/meshes/schwarz_p_20x3x20.obj"), mesh)
PY
```

</details>

## Read, resume and export a run

Each converged, collision-free increment saves `frame_*/state.u` (displacement from rest) and `frame_*/step.json` (case identity, load step, signed applied force and free residual). At full load, `load.json` reports mean axial top displacement, bottom reaction and force per loaded vertex. Check that the positive bottom reaction balances the negative applied force. The final shape is in `ret0000.obj`, with displacement in the first column of `deform0000.u`.

For example, if increment 2 is the latest accepted frame, resume at half load and solve the remaining increments:

```sh
build/material/bin/runLoad projects/load/config/schwarz_p_20x3x20.json \
  --resume build/load/schwarz_p_20x3x20/frame_000002
build/material/bin/exportLoadABC projects/load/config/schwarz_p_20x3x20.json
```

Keep the same mesh, material, contact parameters and load schedule on restart. Use a fresh output directory to branch from an earlier frame. The exporter writes `load.abc` at 24 fps. A complete run contains the rest shape and four accepted shapes.

## Code and tests

| Where | Responsibility |
|---|---|
| [src/runLoad.cpp](src/runLoad.cpp) | Reads the case, distributes each load increment, calls Newton, saves accepted frames and computes the final reaction and displacement report. |
| [src/faceLoadDofs.cpp](src/faceLoadDofs.cpp) | Selects the clamped and loaded degrees of freedom from the rest geometry and axis. |
| [src/exportLoadABC.cpp](src/exportLoadABC.cpp) and [shared checkpoint code](../checkpoint/) | Read accepted frames and write the shell animation using the same checkpoint and archive routines as compression. |
| [runIPCSimSetup.cpp](../../src/simulationRunner/runIPCSimSetup.cpp) and [NewtonSolver.cpp](../../src/core/nonlinearOptimization/NewtonSolver.cpp) | Assemble the native shell and self IPC, and solve static equilibrium. |

```sh
ctest --test-dir build/material -R '^load_static_equilibrium$' --output-on-failure
```

The [CLI test](test/test_load.py) generates a small prism mesh, checks force sharing, fixed supports and reaction balance, compares single-increment and ramped solutions, and verifies checkpoint restart and ABC export. It also checks that the two formal presets agree on shell and contact parameters. The large Schwarz P mesh is only needed for the production case.
