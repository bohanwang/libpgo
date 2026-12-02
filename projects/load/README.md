# Static top-face loading

Put the loading axis, final force and number of increments in the `load` object:

```json
{
  "load": { "axis": "y", "total-force": 45523079.612554915, "load-steps": 4 }
}
```

`runLoad` selects the two faces along the configured `axis` from the scaled
rest mesh. Vertices within `1e-8` of the minimum coordinate are fixed in all
three displacement components. Vertices within `1e-8` of the maximum share
`total-force` equally along the negative axis. The vertex sets are recomputed
when the mesh, scale or axis changes.

The force reaches full magnitude in `load-steps` equal increments. At each
increment, `runLoad` combines libpgo's shell and self-IPC energies with
`LinearPotentialEnergy` weighted by −1 for the external work. It passes
the fixed DOFs and their values directly to libpgo's static `NewtonSolver`.

## Schwarz P example

The 20×3×20 example uses the same Schwarz P cell, y axis, nominal thickness
and total load as the undeformed baseline in
`fit_micro_design/output/design/ring_baseline20`. The design code distributes
the load in proportion to each top vertex's tributary shell area. This project
distributes it equally. The example uses libpgo's native `koiter-stvk` and self IPC. Its membrane and bending moduli
are specified separately to reproduce the plane-stress coefficients at
`E = 1e8`, `ν = 0.35` and thickness `0.063682061`. Generate these native
JSON fields with `python3 projects/convert_koiter.py 1e8 0.35 0.063682061`. The design code uses a neo-Hookean membrane with Koiter
bending and can load a plastically relaxed shape. This example starts from
the undeformed tiled shell.

Download [schwarz_p_20x3x20.obj.xz from Google Drive](https://drive.google.com/file/d/1iEzCbFBDCfG8WLCmji0u_5fajlM5n4Fg/view)
into `projects/load/meshes/` and extract it from the repository root:

```sh
xz -dk projects/load/meshes/schwarz_p_20x3x20.obj.xz
```

The OBJ can also be generated with the sibling fit_micro Python environment:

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

The generated mesh has 2,449,080 vertices, 4,867,200 triangles and 15,600
vertices on each loaded or fixed face. Build and run from the libpgo root using
a configured build with projects enabled:

```sh
cmake -S . -B build/material
cmake --build build/material --target runLoad
build/material/bin/runLoad projects/load/config/schwarz_p_20x3x20.json
```

At the final accepted load the runner writes the standard IPC outputs `deform0000.u`
(displacements in column one) and `ret0000.obj`, plus `load.json`. The report includes the applied
axial force, bottom support reaction, free-DOF residual and mean axial top
displacement. Compression gives a negative applied force and a positive support
reaction. Use a fresh output directory to keep independent experiments.

## Checkpoints and restart

Every converged, collision-free increment publishes a directory such as
`frame_000002/` under `output`. Its `state.u` stores the displacement from
rest. Its `step.json` records the case and mesh fingerprint, increment number,
signed total force and free residual. The complete directory is renamed into
place after both files have been written.

For the four-increment Schwarz P example, resume after increment 2 with:

```sh
build/material/bin/runLoad projects/load/config/schwarz_p_20x3x20.json \
  --resume build/load/schwarz_p_20x3x20/frame_000002
```

In the same output directory, resume its latest accepted frame. To branch from
an earlier frame, set `output` to a fresh directory. Keep the same mesh, load
schedule, material and solver settings. The thread count can change. Resuming
the final frame recreates the final outputs without another solve.

## Export the animation

With Alembic enabled, export the accepted frames from the configured output directory:

```sh
cmake --build build/material --target exportLoadABC
build/material/bin/exportLoadABC projects/load/config/schwarz_p_20x3x20.json
```

The exporter writes `load.abc` in that directory at 24 fps. A history starting
at increment 1 includes a rest sample. The complete four-increment example
therefore has five samples. A fork starting later contains only its own accepted
frames. Re-run the exporter to include newly accepted increments.
