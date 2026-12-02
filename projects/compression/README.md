# Displacement-controlled plate compression

`runCompression` measures the force required to compress a finite tiled shell between two frictionless plates. The [Neovius 5×5×3 preset](config/neovius_5x5x3.json) prescribes the **plate gap** and solves for the shell shape and both plate reactions. For a prescribed force on selected vertices, see the [top-face loading project](../load/README.md).

## What the Neovius case measures

Let `L` be the rest height along z. At compression `s`, each plate moves inward by `sL/2`, leaving a gap of `(1-s)L`. The preset advances by `delta-s = 0.005` to `s = 0.60` in 120 fixed increments. The final gap is 40% of the initial height.

- A vertex penetrating a plate by depth `δ` contributes `½ k δ²`, with `plate-stiffness = 2e7`. The plates exert only normal forces. Three lateral displacement constraints remove rigid motion and leave the axial displacements free.
- The shell uses native `koiter-stvk` with rest curvature. The membrane and bending coefficients in the JSON correspond to physical `E = 1e6`, `ν = 0.35` and thickness `0.06`. Regenerate them with `python3 projects/convert_koiter.py 1e6 0.35 0.06`. Self-contact uses IPC with `ipc-dhat = 0.008` and `ipc-kappa = 1.2e4`.
- At each gap, CPU Newton starts from the last accepted displacement. The preset uses 64 TBB threads, up to 1500 iterations per increment and a free-force tolerance of `1e-5`. Each accepted frame has passed Newton convergence and the collision-free check. A failed Newton solve stops the loading loop.

## Project-specific JSON fields

The only project-specific addition to the generic IPC JSON is the required top-level `compression` object. Mesh, shell material, self IPC, Newton settings, threads and output keep their usual top-level fields.

```json
{
  "compression": { "axis": "z", "s": 0.6, "delta-s": 0.005, "plate-stiffness": 2e7 }
}
```

| Field inside `compression` | Accepted value | Meaning |
|---|---|---|
| `axis` | Required string, `x`, `y` or `z` | Plate normal. The extrema of the scaled rest mesh along this axis give the initial plate positions and gap `L`. |
| `s` | Required number, `0 ≤ s < 1` | Target fraction of the initial gap removed. The final gap is `(1-s)L`. |
| `delta-s` | Optional positive finite number | Increment in the dimensionless compression fraction. Each full increment moves each plate by `delta-s × L / 2`. The last increment is clipped to the target. Omit it for a single solve at the target, including a rest solve when `s = 0`. |
| `plate-stiffness` | Required positive finite number | Normal penalty stiffness per penetrating vertex. A penetration of depth `δ` gives force magnitude `kδ`. The separate top-level `ipc-kappa` controls shell self-contact. |

Use a static CPU shell at rest, zero gravity, frictionless self IPC and no external IPC objects. Supply `"fixed-vertices": []` at the top level. The runner sets the three lateral constraints itself.

## Run the example

Run these commands from the repository root. Download `neovius_5x5x3.obj` from the [public mesh folder](https://drive.google.com/drive/folders/1aGxPiPHQ1-ROZ6v11lZtQVW8gRqDdCHz) into `projects/compression/meshes/`. For the regression tests below, download `schwarz_p_2x1x1.obj` into the same directory. Install the dependencies listed in the [source build guide](../../docs/guide/build/build-from-source.md).

```sh
cmake -S . -B build/material -DCMAKE_BUILD_TYPE=Release \
  -DPGO_ENABLE_FULL=ON -DPGO_BUILD_SUBPROJECTS=ON \
  -DPGO_ENABLE_ALEMBIC=ON -DPGO_BUILD_TESTS=ON
cmake --build build/material --target runCompression exportCompressionABC compression_material_test
build/material/bin/runCompression projects/compression/config/neovius_5x5x3.json
```

The JSON resolves `surface-mesh` and `output` relative to the config file. This preset writes under `build/compression/neovius_5x5x3_z040/`. Append `--newton-log` to the solver command for per-iteration residuals and step lengths.

## Read, resume and export a run

`compression.json` reports the latest Newton attempt. Compare `before` and `after` to see how the shell equilibrates **at the same plate gap**. The former samples the incoming shape just after the plates move. The latter samples the accepted shape. Both contain shell and IPC energies, separate plate penalty energies and positive compressive reaction magnitudes. On Newton failure, read `stop_reason`, `residual` and `last_accepted_step`.

Each accepted increment writes `frame_*/state.u` (displacement from rest) and `frame_*/step.json` (case identity and report). For example, if step 20 is the latest accepted frame:

```sh
build/material/bin/runCompression projects/compression/config/neovius_5x5x3.json \
  --resume build/compression/neovius_5x5x3_z040/frame_000020
build/material/bin/exportCompressionABC projects/compression/config/neovius_5x5x3.json
```

Use a fresh output directory to branch from an earlier frame. Keep the physical model and step grid consistent. A checkpoint on the grid can continue to a larger target. The exporter writes `compression.abc` from available frames at 24 fps and includes the rest shape when the history begins at step 1.

## Code and tests

| Where | Responsibility |
|---|---|
| [src/runCompression.cpp](src/runCompression.cpp) | Reads the case, advances the plates, calls Newton and publishes measurements and frames. |
| [src/plateGeometry.cpp](src/plateGeometry.cpp) and [src/platePenaltyEnergy.cpp](src/platePenaltyEnergy.cpp) | Select the initial planes and lateral constraints, and evaluate the unilateral plate energy, derivatives and reactions. |
| [src/compressionCheckpoint.cpp](src/compressionCheckpoint.cpp) and [src/exportCompressionABC.cpp](src/exportCompressionABC.cpp) | Define the compression checkpoint identity and animation entry point. Both projects use [shared checkpoint and ABC code](../checkpoint/). |
| [runIPCSimSetup.cpp](../../src/simulationRunner/runIPCSimSetup.cpp) and [NewtonSolver.cpp](../../src/core/nonlinearOptimization/NewtonSolver.cpp) | Assemble the native shell and self IPC, and solve static equilibrium. |

```sh
ctest --test-dir build/material -R '^compression_(material|fixed_steps)$' --output-on-failure
```

The [material test](test/compressionKoiterTest.cpp) compares shell energy, directional gradient and Hessian against fit_micro. The [CLI test](test/test_compression.py) uses Schwarz P 2×1×1 at `s = 0.005, 0.010, 0.015` to check plate energies and reactions, restart equivalence and ABC export. IPC energy is zero in these three reference frames. Large-deformation self-contact in the Neovius preset is a separate experiment.
