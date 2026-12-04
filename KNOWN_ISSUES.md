# Known issues

Bugs that have been found and confirmed but are not fixed yet. Each entry says where the problem is, what goes wrong, and what a fix could look like.

## The Newton step limit skips a NaN bound

- **Where:** `PotentialEnergies::computeMaxStepSize` in `src/core/nonlinearOptimization/potentialEnergies.cpp`.
- **What goes wrong:** before each line search, every energy term reports the largest fraction of the Newton step it allows; the limiter for inverting elements and the contact step checks work this way. The terms are combined with `if (s < maxStepSize) maxStepSize = s;`. A NaN bound makes that comparison false, so the term is skipped and the step is not limited by it, as if the term allowed the full step.
- **Effect:** none observed. No example or test produces a NaN bound; it would take a degenerate element or a non-finite state. If it happens, a step that should have been shortened is taken in full. A step that ends in a non-finite energy is still rejected by the line search, but a finite one that inverts an element or crosses a contact is not.
- **Possible fix:** treat a non-finite bound as an error, stopping the solve with `SOLVE_NUMERICAL_FAILURE`, or as a bound of 0. Either one changes behaviour only in cases that are wrong today.

## `compile_flags_regression` fails in a Ninja build tree

- **Where:** `tests/cmake/compile_flags_regression.cmake`, registered in `tests/CMakeLists.txt`.
- **What goes wrong:** the test configures nested Debug and Release builds with the parent build's generator and then reads `CMakeFiles/<target>.dir/flags.make`. Only the Makefile generators write that file. In a build tree configured with `-G Ninja`, the test always fails with "Expected release flags.make at ...", whatever the flags are.
- **Effect:** `ctest` reports one failure in every Ninja build tree. With CMake's default generator on Linux (Unix Makefiles), which the presets use because they set none, the test runs and passes.
- **Possible fix:** run the nested configure with `-G "Unix Makefiles"` regardless of the parent generator, or read the flags from `compile_commands.json` (`CMAKE_EXPORT_COMPILE_COMMANDS=ON`), which both generators write.
