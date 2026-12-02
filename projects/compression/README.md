# Static plate compression

`runCompression` compresses a tiled TPMS shell between two frictionless plates.
It uses libpgo's CPU Newton solver for static equilibrium, IPC for shell
self-contact, and a quadratic penalty for vertices that penetrate either plate.

## Choose a case

Put the plate settings in the `compression` object. The 5×5×3 cases use:

```json
{
  "compression": { "axis": "z", "s": 0.6, "delta-s": 0.005, "plate-stiffness": 2e7 }
}
```

The load parameter `s` is the fraction of the initial height `L` removed along
the loading axis. At `s = 0` the shell is at rest. At `s = 0.60` each plate
has moved inward by `0.30L`, leaving a gap of `0.40L`.

| Case | Config | Target `s` | Fixed increment `delta-s` | Scheduled steps |
|---|---|---:|---:|---:|
| Schwarz P 2×1×1 regression | [schwarz_p_2x1x1.json](config/schwarz_p_2x1x1.json) | 0.015 | 0.005 | 3 |
| 5×5×3 compression experiments | [One JSON per mesh](config/) | 0.60 | 0.005 | 120 |

The seven 5×5×3 meshes are Gyroid, IWP, Model Iso Nu, Neovius, Schwarz D,
Schwarz P and Weighted Schwarz P. Every example uses the fit_micro static plate increment of `0.005` along z.
The 5×5×3 targets also match their corresponding fit_micro cases. This runner uses fixed steps.
If Newton fails, it records the failure and stops at the last accepted frame.

## Prepare the mesh and build

Run the commands below from the repository root. Download the OBJ matching
your config into `projects/compression/meshes/` and keep its filename.
The regression tests need only `schwarz_p_2x1x1.obj`. [Mesh downloads on Google Drive](https://drive.google.com/drive/folders/1aGxPiPHQ1-ROZ6v11lZtQVW8gRqDdCHz)

To fetch all eight meshes with an authenticated rclone remote named `gdrive`, run

```sh
rclone copy gdrive: projects/compression/meshes \
  --drive-root-folder-id 1aGxPiPHQ1-ROZ6v11lZtQVW8gRqDdCHz --include '*.obj'
```

Build the solver, Alembic exporter and regression test with the usual libpgo
dependencies. [Source build guide](../../docs/guide/build/build-from-source.md)

```sh
cmake -S . -B build/material -DCMAKE_BUILD_TYPE=Release \
  -DPGO_ENABLE_FULL=ON -DPGO_BUILD_SUBPROJECTS=ON \
  -DPGO_ENABLE_ALEMBIC=ON -DPGO_BUILD_TESTS=ON
cmake --build build/material --target runCompression exportCompressionABC compression_material_test
```

## Run and inspect a result

For the Schwarz P 5×5×3 experiment, run

```sh
build/material/bin/runCompression projects/compression/config/schwarz_p_5x5x3.json
```

The 5×5×3 configs set `"threads": 64` for host-side TBB work. The solver
prints the active TBB limit at startup. You can change this setting when
resuming a checkpoint or exporting an animation.

This config writes to `build/compression/schwarz_p_5x5x3_z040/`. Both
`output` and `surface-mesh` resolve relative to the JSON file. Each step starts
from the previous accepted shape. The solver moves the plates to the target
gap, holds them there, and solves for the shell displacement. Each penetrating
vertex contributes `½ k δ²` for penetration depth `δ` and `plate-stiffness`
`k = 2e7`. Three lateral displacement constraints on the lower face remove
rigid motion and leave all axial displacements free. A target between scheduled
steps gets a shorter final increment. Omitting `delta-s` requests one step.

| Output | What it contains |
|---|---|
| `compression.json` | Latest Newton attempt, including its status and residual. On Newton failure, `last_accepted_step` identifies the restart point (0 means no step was accepted). |
| `frame_000001/step.json`, … | Case identity and the accepted step's report, including `s`, plate positions, residual and readings. |
| `frame_000001/state.u`, … | Full displacement from the rest mesh in libpgo binary matrix format. |

Within each report, `before` evaluates the incoming shape **after the plates
move**, and `after` evaluates the converged shape at those same plate positions.
Both include shell and IPC energies, each plate's penalty energy, and each
plate's reaction as a positive compressive magnitude. The residual is the
largest absolute force on a free degree of freedom.

Set the [shared FEM option](../../examples/README.md#elastic-hessian-projection) `"project-elastic-hessian": false` to use the unprojected shell-element
Hessian for Newton directions. The default is `true`, which clamps negative
shell-element eigenvalues to zero. This setting can change on restart and is
recorded in each step report. Append `--newton-log` after the config and any
resume arguments to log the residual and step lengths at every Newton iteration.

## Resume from a checkpoint

Use the latest accepted frame to continue in the same output directory. For
example, if the Schwarz P 5×5×3 run stopped after accepting step 20 (`s=0.10`),

```sh
build/material/bin/runCompression projects/compression/config/schwarz_p_5x5x3.json \
  --resume build/compression/schwarz_p_5x5x3_z040/frame_000020
```

To branch from an earlier frame, set `output` to a fresh directory and pass the
original frame path to `--resume`. Keep the mesh, resolved `delta-s`, and
all other case settings the same. You can extend the target `s` when resuming
from a frame on the fixed-step grid. New frames keep their original step numbering.

Earlier project checkpoints with explicit IPC stiffness can also resume under the
equivalent native parameters. A material-dependent IPC heuristic changes stiffness
under conversion, so those checkpoints require a fresh run.

## Export the shell animation

Pass the run's config to the exporter once at least one frame has been accepted.

```sh
build/material/bin/exportCompressionABC projects/compression/config/schwarz_p_5x5x3.json
```

Open `build/compression/schwarz_p_5x5x3_z040/compression.abc` in an Alembic
viewer. The archive contains the shell at 24 fps, one sample per accepted
loading step. A history starting at step 1 also includes the rest shape, so a
complete 120-step run produces 121 samples. A branch written into a fresh
directory starts at its first saved frame. Re-run the exporter during or after
a simulation to replace the animation with the available history.

## Shell material

All compression cases use libpgo's native `koiter-stvk`. The JSON files
contain native membrane and bending parameters. Generate those fields from
fit_micro's Young's modulus, Poisson ratio and thickness with:

```sh
python3 projects/convert_koiter.py 1e6 0.35 0.06
```

To match plane stress, set ν′ = ν/(1+ν) and E′ = E(1+ν′)/(1+ν).
Use E′/4 for the membrane (fit_micro measures half the metric change),
E′ for bending, and the original thickness for both. The command prints
the following native values for the compression cases.

| Config field | Value |
|---|---:|
| `shell-youngs-modulus` | 233196.15912208505 |
| `shell-bending-youngs-modulus` | 932784.6364883402 |
| `shell-poisson-ratio` and `shell-bending-poisson-ratio` | 0.25925925925925924 |

## Regression tests

```sh
ctest --test-dir build/material -R '^compression_(material|fixed_steps)$' --output-on-failure
```

The [material test](test/compressionKoiterTest.cpp) checks assembled shell energy, directional gradient
and Hessian against fit_micro. The [CLI test](test/test_compression.py) uses Python 3 to
compare the three accepted Schwarz P 2×1×1 steps with fit_micro's energies and
plate reactions. It also compares the final displacement of a restart from
step 2 with the uninterrupted solve and exercises ABC export when enabled.
