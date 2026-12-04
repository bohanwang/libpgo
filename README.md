## libpgo: Library for Physically based Simulation (P), Geometric Shape Modeling (G), and Optimization (O)

The library is designed to primarily focus on physically based simulations, geometric shape modeling, and optimization.
The source code extends [VegaFEM](https://viterbi-web.usc.edu/~jbarbic/vega/) and is designed for academic research purposes.

---

## Prebuilt (Experimental)
The wheel packages of the following platforms have been provided for ease of use. They are in the `./dist` folder:
- Ubuntu 24.04: `ubuntu24.04/pypgo-0.0.3-cp312-cp312-linux_x86_64.whl` (Python 3.12) and `ubuntu24.04/pypgo-0.0.2-cp311-cp311-linux_x86_64.whl` (Python 3.11). Note that you still need to install `gmp` and `mpfr` as suggested in the prerequisites. You may `apt install` them if needed.
- Ubuntu 22.04: `ubuntu22.04/pypgo-0.0.2-cp311-cp311-linux_x86_64.whl`. Note that you still need to install `gmp` and `mpfr` as suggested in the prerequisites. You may `apt install` them if needed. This version depends on a lower version of the libc, so it should be more compatible.
- Windows: `win11/pypgo-0.0.3-cp312-cp312-win_amd64.whl` (Python 3.12) and `win11/pypgo-0.0.2-cp311-cp311-win_amd64.whl` (Python 3.11). The packages are built under Windows 11, Visual Studio 2022. In theory, they support other windows platforms.
- MacOS Arm: `macosx15_arm/pypgo-0.0.3-cp312-cp312-macosx_26_0_arm64.whl`, built under Tahoe 26.0.1 on Apple M3, and `macosx15_arm/pypgo-0.0.2-cp311-cp311-macosx_15_0_arm64.whl` for macOS 15.

Do `pip install ./dist/your-chosen.whl` to install the package. Note that the packages are experimental, and that they were built before the fixes listed under "unreleased" in [`release-notes.txt`](./release-notes.txt); build from source to get those.

---

## Prerequisites

1. CMake >= **3.28** (>= **3.29** to use the presets in `CMakePresets.json`, such as `cmake --preset base_no_mkl`)\
    We use several functionalities that are only supported by 3.28+. 
    > In most cases, both system's CMake and Conda Environment's CMake have a lower version of CMake unfortunately. In this situation, please install a new CMake into your system. The latest CMake, either pre-built binaries or source files, can be obtained directly from the [official](https://cmake.org/download/) website. Once installed, hook `cmake` to the newly installed one, either by adding the `your-new-cmake/bin` to the front of the `PATH` or by replacing the existing `cmake` executable with the new one.

2. Compilers
    1. GCC **11 or newer** for Ubuntu\
        We use C++20, so GCC 11 or newer is required. The current code is tested with GCC 16.2. You can get new gcc using `apt` or compile a new one from its source code.

    2. Apple Clang (We tested on 15.0.0, Mac OS 14.5)\
        Earlier versions might work if it supports C++20.

    3. Visual Studio 2022 (We tested on 17.9.5, Windows)\
        Earlier Visual Studio 2022 versions might work.

3. GMP and MPFR for **Ubuntu** and **Mac OS**\
    This can be installed on Ubuntu by

    ```bash
        sudo apt install libgmp-dev libmpfr-dev
    ```

    Or it can be installed on Mac OS by

    ```bash
        brew install gmp mpfr imath
    ```

4. (Optional) Ninja\
    It can be installed by

    ```bash
        pip install ninja
    ```

    for better compilation performance

5. (Optional) numpy\
    This is used for running tests.

## Compilation

Going forward, it is assumed that all specified prerequisites are installed and that a Conda environment is used for python.

Install prerequisites:

```bash
    conda install tbb tbb-devel mkl mkl-devel
    conda install conda-forge::imath
```

### Windows & Ubuntu

Install libpgo:

```bash
    cd libpgo
    pip install .
```

If `ninja` has been installed, it will compile source files in parallel. If it is not installed,
set `CMAKE_BUILD_PARALLEL_LEVEL` to `n`, where `n` is the number of threads for compilation, to control the parallel compilation.

### Mac OS

Install libpgo

```bash
    cd libpgo
    pip install .
```

## Usage & Test

We provide three python scripts to test the installation.

1. `pgo_test_01.py`. It runs a few basic pgo APIs.

    ```bash
        cd examples
        python ../src/python/pypgo/pgo_test_01.py
    ```

    The expected result will look like

    ```text
    Opening file torus.veg.
    #vtx:564
    #tets:1950
    L Info:
    10067040
    (10067040,)
    (10067040,)
    125.0
    GTLTLG Info:
    503400
    (503400,)
    (503400,)
    9.695578e+06
    [[  6.958279    0.          0.        -17.495821    0.          0.
       13.10052     0.          0.         -2.5629783   0.          0.       ]
     [  0.          6.958279    0.          0.        -17.495821    0.
        0.         13.10052     0.          0.         -2.5629783   0.       ]
     [  0.          0.          6.958279    0.          0.        -17.495821
        0.          0.         13.10052     0.          0.         -2.5629783]
     [ -5.1109824   0.          0.         10.111505    0.          0.
        8.160282    0.          0.        -13.160804    0.          0.       ]
     [  0.         -5.1109824   0.          0.         10.111505    0.
        0.          8.160282    0.          0.        -13.160804    0.       ]
     [  0.          0.         -5.1109824   0.          0.         10.111505
        0.          0.          8.160282    0.          0.        -13.160804 ]
     [ 23.97409     0.          0.         -6.634346    0.          0.
       -1.4866991   0.          0.        -15.853046    0.          0.       ]
     [  0.         23.97409     0.          0.         -6.634346    0.
        0.         -1.4866991   0.          0.        -15.853046    0.       ]
     [  0.          0.         23.97409     0.          0.         -6.634346
        0.          0.         -1.4866991   0.          0.        -15.853046 ]]
    ```

2. `pgo_run_sim.py`. It reads an input config file and runs the simulation, as the `runSim` tool does. It runs the tetrahedral examples in `examples/`: `box`, `box-hang`, `box-with-sphere`, `bunny`, `dragon` (a static solve), and `dragon-dyn`. The cubic-mesh examples under `examples/cubic` need `runSim` (see [Cubic Mesher](#cubic-mesher)). Take the box example for illustration. You can run the box example from the repository root using the following command.
   
    ```bash
        python src/python/pypgo/pgo_run_sim.py examples/box/box.json
    ```

    The output folder is resolved relative to the config file, so the box example writes a `retNNNN.obj` surface to `examples/box/ret-box/` every `dump-interval` steps. (`runSim` on the same config also writes a `deformNNNN.u` state file for every step.) The `box` and `box-hang` examples finish in minutes. The others take much longer with `runSim` (`base` preset): on 16 cores, `bunny` took about 42 minutes and `box-with-sphere` about 4 hours. `dragon-dyn` took about 11 hours: 5.7 hours for its first 813 steps on 16 cores, where a step takes 35 to 60 seconds once the dragon reaches the ground, and 5.3 hours for the other 3187 steps on 64 cores.

    All simulation tools use implicit backward Euler (BE) time integration. `src/tools/runSim/runSim.cpp` also contains a TR-BDF2 integrator (it does not support friction), commented out, that can be swapped in. The box example should look like the first animation under [Examples](#examples).

3. `pgo_dump_abc.py`. It creates the abc file that can be used for blender/maya from config file `anim.json`. Essentially, it takes the simulation output `.obj` sequences and output a `.abc` file.

    ```bash
        python src/python/pypgo/pgo_dump_abc.py examples/box/anim.json examples/box/
    ```

    The `convertAnimation` tool provides the same conversion on the CLI (replace `<preset>` with the build preset you used, e.g. `base_no_mkl`):

    ```bash
        build/<preset>/bin/convertAnimation examples/box/anim.json
    ```

    If the optional second argument is omitted, the tool writes `.abc` files into the folder containing `anim.json`, and each output filename uses the mesh `name` field from the config. Faces are written clockwise, as Alembic readers such as Maya expect.

    `sequence-range` is `[first, last)`: frames `first` to `last - 1` are converted. With `"save-cache": 1` at the top level of the config, the driving displacements of each mesh are cached in `<name>-uAll.u` next to the config and reused by later conversions; the cache is rebuilt when it is older than the config, the driving mesh or a sequence file, or does not match them. Without it, nothing is cached.

    An optional per-mesh `"scale": "embedded,embedding,displacement"` (default `"1,1,1"`) scales the display mesh (`embedded`) and the driving mesh (`embedding`). `objmesh` frames are read in the driving mesh file's units and scaled with the driving mesh, then the motion is multiplied by `displacement`, so a frame equal to the rest pose stays at the scaled rest pose. `u`/`uall` displacement files are multiplied by `displacement` only; if a file is in the driving mesh file's units, set `displacement` equal to `embedding`.

## Examples

Each example folder under `examples/` holds a config and its meshes; most also hold an `anim.json` for the Alembic conversion. The animations below were rendered from the `retNNNN.obj` frames these configs produce (about 100 evenly spaced frames per example, played at 15 frames per second). Red dots mark held vertices. Where the ground block `examples/bottom.obj` is in view, grid lines show the shallow bowl in its top face.

<table>
  <tr><th colspan="3">Tetrahedral meshes: <code>runSim</code> and <code>pgo_run_sim.py</code></th></tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/box/box.gif" width="260" alt="box"><br><code>box</code><br><sub>A soft cube falls into the shallow bowl in the ground block, bounces and comes to rest.</sub></td>
    <td align="center" width="33%"><img src="./examples/box-hang/box-hang.gif" width="260" alt="box-hang"><br><code>box-hang</code><br><sub>A cube held at one corner (red) swings under gravity.</sub></td>
    <td align="center" width="33%"><img src="./examples/box-with-sphere/box-with-sphere.gif" width="260" alt="box-with-sphere"><br><code>box-with-sphere</code><br><sub>A soft slab and a sphere drop onto a block; the sphere settles on the slab.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/bunny/bunny.gif" width="260" alt="bunny"><br><code>bunny</code><br><sub>A bunny drops onto a block.</sub></td>
    <td align="center" width="33%"><img src="./examples/dragon-dyn/dragon-dyn.gif" width="260" alt="dragon-dyn"><br><code>dragon-dyn</code><br><sub>A dragon drops into the bowl in the ground block and, with no friction or damping, slides back and forth across it.</sub></td>
    <td align="center" width="33%"><img src="./examples/dragon/dragon-rest.png" width="260" alt="dragon"><br><code>dragon</code><br><sub>Static solve: the rest shape, with the held vertices in red.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/dragon/dragon-deformed.png" width="260" alt="dragon"><br><sub>The static equilibrium under gravity.</sub></td>
    <td align="center" width="33%"><img src="./examples/shell/shell.gif" width="260" alt="shell"><br><code>shell</code><br><sub>Run with <code>runShellSim</code>: a rubber sheet held along the left part of its top edge (red); the tool releases it after half the steps and it falls onto the ground.</sub></td>
    <td></td>
  </tr>
  <tr><th colspan="3">Cubic meshes: <code>runSim</code> (see <a href="./examples/cubic/README.md"><code>examples/cubic</code></a>)</th></tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/cubic/box/box.gif" width="260" alt="cubic/box"><br><code>cubic/box</code><br><sub>As <code>box</code>, on a cubic mesh.</sub></td>
    <td align="center" width="33%"><img src="./examples/cubic/box-hang/box-hang.gif" width="260" alt="cubic/box-hang"><br><code>cubic/box-hang</code><br><sub>As <code>box-hang</code>; the held corner is a different one.</sub></td>
    <td align="center" width="33%"><img src="./examples/cubic/bunny/bunny.gif" width="260" alt="cubic/bunny"><br><code>cubic/bunny</code><br><sub>As <code>bunny</code>.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/cubic/dragon-dyn/dragon-dyn.gif" width="260" alt="cubic/dragon-dyn"><br><code>cubic/dragon-dyn</code><br><sub>As <code>dragon-dyn</code>, on a cubic mesh.</sub></td>
    <td></td>
    <td></td>
  </tr>
  <tr><th colspan="3">IPC contact: <code>runIPCSim</code> (see <a href="./examples/ipc/README.md"><code>examples/ipc</code></a>)</th></tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/ipc/tet/box-hang/box-hang.gif" width="260" alt="ipc/tet/box-hang"><br><code>ipc/tet/box-hang</code><br><sub>As <code>box-hang</code>.</sub></td>
    <td align="center" width="33%"><img src="./examples/ipc/cubic/box-hang/box-hang.gif" width="260" alt="ipc/cubic/box-hang"><br><code>ipc/cubic/box-hang</code><br><sub>As <code>cubic/box-hang</code>.</sub></td>
    <td align="center" width="33%"><img src="./examples/ipc/cubic/box-with-sphere/box-with-sphere.gif" width="260" alt="ipc/cubic/box-with-sphere"><br><code>ipc/cubic/box-with-sphere</code><br><sub>A soft slab and a sphere drop onto the floor plane y = &minus;1.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="./examples/ipc/shell/shell.gif" width="260" alt="ipc/shell"><br><code>ipc/shell</code><br><sub>A rubber sheet held along the left part of its top edge (red), with self-contact.</sub></td>
    <td></td>
    <td></td>
  </tr>
</table>

## Tools

### Simulation tools

Three command-line tools run a simulation from a JSON config (`<tool> <config.json>`). They differ in what they simulate and in how they handle contact:

| Tool | What it simulates | Contact | Examples |
| --- | --- | --- | --- |
| `runSim` | A volume: a tetrahedral (`tet-mesh`) or cubic (`cubic-mesh`) `.veg` mesh, with a display surface (`surface-mesh`) that moves with it. Dynamic or static (`sim-type`). | Penalty: springs that push surfaces apart once they overlap, against obstacle meshes (`external-objects`, with optional friction) and between parts of the surface. Surfaces sink into obstacles and into each other a little, less with a larger `contact-stiffness`; `contact-stiffness` 0 turns contact off. | `examples/box`, `box-hang`, `box-with-sphere`, `bunny`, `dragon`, `dragon-dyn` and `examples/cubic/*`. `pgo_run_sim.py` runs the same configs. |
| `runShellSim` | A thin sheet (`surface-mesh`, `koiter-stvk`; see [Shell Simulation](#shell-simulation)). Dynamic or static. A dynamic run releases the `fixed-vertices` after half its steps. | Penalty against obstacle meshes (`external-objects`), on either side of the sheet; IPC (below) between parts of the sheet. | `examples/shell` |
| `runIPCSim` | A sheet, or a tetrahedral or cubic volume. Dynamic only. | IPC (Incremental Potential Contact) for all contact: a barrier keeps surfaces a small distance apart, and each Newton step is shortened so that no part of the surface passes through another. A run stops if its start state already intersects. There are no obstacle meshes and no friction; the only ground is an optional flat floor (`use-floor`), which is a penalty. | `examples/ipc/*` |

The IPC examples have their own folder because `runIPCSim` takes different config keys (`ipc-dhat` and `ipc-kappa`, or `ipc-heuristic`, and the floor keys) and rejects `external-objects`. Most repeat a scene from the other folders: `ipc/tet/box-hang` and `ipc/cubic/box-hang` are `box-hang` and `cubic/box-hang` with IPC, `ipc/cubic/box-with-sphere` drops a slab and a sphere on a coarse cubic mesh onto a floor plane, and `ipc/shell` is the `examples/shell` sheet, held for the whole run, with no ground. See [`examples/ipc/README.md`](./examples/ipc/README.md).

With `--log`, a tool also writes its command-line output to a file: `runSim` and `runShellSim` to `<config name>.log` next to the config, `runIPCSim` to `runIPCSim.log` in the output folder. All three use implicit backward Euler time integration and write their frames to the config's `output` folder (see [Notes on the simulation tools](#notes-on-the-simulation-tools)).

### Cubic Mesher

`cubicMesher` converts a closed triangle surface mesh in `.obj` format into a cubic volumetric `.veg` mesh and can optionally export the extracted cubic surface as `.obj`.

Build the tool:

```bash
    cmake --preset base_no_mkl
    cmake --build build/base_no_mkl --target cubicMesher
```

Basic usage:

```bash
    build/base_no_mkl/bin/cubicMesher \
        --input-mesh examples/cubic/box/box.obj \
        --resolution 4 \
        --output-mesh examples/cubic/box/box.veg \
        --output-surface examples/cubic/box/box-surface.obj \
        --E 10000000 \
        --nu 0.45 \
        --density 1000
```

Main arguments:

- `--input-mesh`: input closed triangle mesh in `.obj`
- `--resolution`: number of cubic cells along the shortest input AABB edge
- `--output-mesh`: output cubic `.veg`
- `--output-surface`: optional extracted surface `.obj`
- `--E`, `--nu`, `--density`: isotropic material parameters written into the output mesh

Generated sample cubic assets are stored under `examples/cubic/`. See [`examples/cubic/README.md`](./examples/cubic/README.md) for the exact commands and parameters used for `box`, `box-hang`, `bunny`, and `dragon-dyn`. IPC examples for `runIPCSim` are described in [`examples/ipc/README.md`](./examples/ipc/README.md).

### Shell Simulation

Build the shell simulation CLI:

```bash
    cmake --preset base_no_mkl
    cmake --build build/base_no_mkl --target runShellSim
```

Run the bundled shell example:

```bash
    build/base_no_mkl/bin/runShellSim examples/shell/shell.json
```

To also write the command-line output to `examples/shell/shell.log`, add `--log`:

```bash
    build/base_no_mkl/bin/runShellSim examples/shell/shell.json --log
```

The shells of `runShellSim` and `runIPCSim` use `koiter-stvk`, Koiter's shell energy with a St. Venant-Kirchhoff law (`ElasticModel2DFundamentalFormsSTVK`, element parameters `[E, nu, E_b, nu_b, h]`): the membrane density is `h (lambda / 2 tr(G)^2 + mu tr(G^2))` in the Green strain `G`, the bending density `h^3 / 12 (lambda / 2 tr(K)^2 + mu tr(K^2))` in the change of curvature `K`, with the plane-stress Lamé constants `lambda = E nu / (1 - nu^2)` and `mu = E / (2 (1 + nu))` of each pair (membrane `E, nu`, bending `E_b, nu_b`; Poisson's ratios in (-1, 1)). So `E` and `nu` are the sheet's Young's modulus and Poisson's ratio: a plate's bending rigidity is `E_b h^3 / (12 (1 - nu_b^2))`. The material is fixed in these tools: `h` = 3 mm, `E` ≈ 4.76 MPa, `E_b` ≈ 1.19 MPa and `nu = nu_b` = 2/3, the values that reproduce the bundled examples (see the release notes). The mass per rest area is `shell-areal-density`, in kg/m², independent of `h`; without the key it is 100. The shell examples use 3.3, a 3 mm sheet of rubber (about 1100 kg/m³): at 100 the sheet weighs as much as a 3 cm one, stretches locally by up to about 40% under its own weight while it hangs, and crumples into folds a triangle wide.

### Notes on the simulation tools

These apply to `runSim`, `runShellSim`, `runIPCSim`, and the Python and C entry points that run a config (`pgo_run_sim.py`, `pgo_run_sim_from_config`).

- Errors: a config that cannot be read or is invalid stops the run with a message, before any frame is written; the tools exit with status 1, and the Python and C functions return 1. This includes a `timestep` that is not finite and positive, `dump-interval` < 1, a negative `num-timestep`, an unknown `sim-type`, malformed `.veg` material lines, OBJ faces that reference missing vertices, and fixed vertex IDs outside the mesh. `runIPCSim`, and `runShellSim` in dynamic runs, also stop when the start state has triangles that intersect or touch.
- Fixed vertex files: a vertex listed more than once is attached once, with a warning.
- Output: besides the `retNNNN.obj` surfaces, the command-line tools write a `deformNNNN.u` state file for every step (displacement, velocity and acceleration) to the output folder, through a temporary file, so a killed run never leaves a truncated state. Large meshes produce a lot of data: the full `examples/dragon-dyn` run writes about 2.9 MB per step, 11.5 GB in all.
- Restarts: `runSim` and `runShellSim` resume from the latest `deformNNNN.u` only with `"restart-from-u": true`; otherwise they start at frame 0 and overwrite existing frames. `runIPCSim` does the same and leaves other files in the output folder alone. When it restarts, it skips state files older than a lower frame's: a run that did not restart rewrote the lower frames, so those were left by a longer earlier run.
- Element inversion: with `"enable-material-max-step": true`, `runSim` and `runIPCSim` shorten every Newton step so that no element inverts. It is off by default: it checks every element on every Newton iteration, and both volume materials (`stable-neo`, `stvk-vol`) stay finite when an element inverts.
- Known bugs that are not fixed yet are listed in [KNOWN_ISSUES.md](./KNOWN_ISSUES.md).

---

## Setup without Python (Optional)

If you want to use the library with your C++ code or modify the source code, you may build it without python.

### Windows & Ubuntu

To compile the lib with a basic functionality,

```bash
    cd libpgo
    mkdir build
    cd build
    cmake ..
```

To enable all functionalities, Install [MKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/base-toolkit-download.html). Then,

```bash
    cd libpgo
    mkdir build
    cd build
    cmake .. -DPGO_USE_MKL=1 -DPGO_ENABLE_FULL=1
```

> On Windows, a few extra steps are need before running the above commands. First, the library should be configured in "x64 Native Tools Command Prompt for VS 2022". In addition, before running the commands above, run `c:\Program Files (x86)\Intel\oneAPI\setvars.bat` to setup the environments for MKL, where `c:\Program Files (x86)\Intel\oneAPI` is the path to the oneAPI installation. Once setup, run above commands.

> On Ubuntu, a similar procedure is needed. Before configuring the library, run `bash /opt/intel/oneapi/setvars.sh` to setup the MKL environments for the subsequent cmake configuration.

### Mac OS

To have a basic functionality, use CMake to compile it like on Windows & Ubuntu.

To enable all functionalities,

```bash
    cd libpgo
    mkdir build
    cd build
    cmake .. -DPGO_ENABLE_FULL=1 -DPGO_ENABLE_ALEMBIC=1 -DPGO_ENABLE_GMSH=1
```
The last two flags work only if you have the Imath and gmsh libraries.

---

## Third-party libraries

This library use the following third-party libraries:<br>
alembic, argparse, autodiff, boost, ceres, cgal, eigen (5.0.1), fmt, geogram, gmsh, json, knitro, libigl, mkl, pybind11, spdlog, suitesparse, tbb, tetgen, tinyobj-loader

---

## Licence

This library is developed using [VegaFEM](https://viterbi-web.usc.edu/~jbarbic/vega/) along with various third-party libraries, each governed by their respective licenses. Detailed copyright and license information is included within the majority of the source files.

In instances where specific licensing details are not provided within a source file, the copyright remains with the author. The licensing for those source files adhere to the principles of the pre-existing license framework. For instance, if a source file without licensing details incorporates components that fall under the GPL parts of CGAL, then that file will adhere to the GPL. All other source files default to the MIT License unless stated otherwise.

---

## TODO

- [x] Functional and compilable on three major platforms.
- [ ] Documentation
- [ ] More python interface
- [ ] Cleanup source code with non-MIT/non-FreeBSD licence.
- [ ] GUI
