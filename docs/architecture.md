# Architecture

This repository builds a native Fortran shared library with a small C ABI.
Python supplies the runnable case and NumPy float64 array I/O. A subsequent
JAX backend can implement the same state and step contract and compare against
the pinned Fortran reference.

| Path | Responsibility |
| --- | --- |
| `les/config/apm_constants.F90` | Kernel constants, fixed bin count, driver depletion limits, and unit conversions. |
| `les/config/apm_init_mod.F90` | Standalone module storage and original bin/partition setup. |
| `les/config/apm_intercomparison.py` | Prescribed conditions, initial distribution parameters, time step, duration, and process names. |
| `les/physics/apm/upstream/` | Retained growth, remapping, coagulation, and nucleation-table routines. |
| `les/physics/apm/apm_box.F90` | Box process scheduling and C bindings. |
| `les/physics/apm/box.py` | Shared-library loading, C argument declarations, state copying, validation, and NumPy marshalling. |
| `les/cases/apm_intercomparison.py` | Simulation CLI and CSV output. |
| `scripts/fetch_apm_data.py` | Fetch/verify the external table files. |
| `inputs/*.json` | Pinned source and external-data provenance. |
| `tests/` | Process verification and separate compilation of the original coagulation module. |
| `runs/` | Ignored simulation output. |

`make` compiles in dependency order: constants → initialization → retained
kernels → box driver. The result is `build/libapm_box.dylib` on macOS or
`build/libapm_box.so` on Linux. No GEOS-Chem host modules are linked.

The Python `APM` adapter loads tables once per interpreter. Each call to
`state()` creates bin number, vapor, and dry volume; `step()` copies all three
and returns a `StepResult`. Carry that complete result into the next step.
Integrated nucleation count and condensed molecules are also returned.
`radius_m` is dry bin radius and `volume_cm3` is single-particle pivot volume;
`state.volume_cm3_cm3` is total dry volume concentration per bin.

The C entry points are `apm_initialize`, `apm_grid`, `apm_rates`, `apm_kernel`,
and `apm_step`. Physical quantities and state arrays cross the boundary as
64-bit floats; switches and the nucleation mechanism cross as C integers.
Kernel/state arrays have the original 40-bin dimension. The Python library
adapter is the reference declaration of C argument order. The C step status is
0 for success, 1 before initialization, and 2 for invalid state/conditions.

Initialization reads the 15 pinned text tables (about 402 MB). The original
coagulation and nucleation table precisions are retained. Runtime model state
is tiny compared with the lookup tables. Tables are shared within a process;
the legacy Fortran modules are not promised thread-safe. Use separate worker
processes for concurrent intercomparison members.

The original upstream checkout under `inputs/geos-chem-14.8.0/` is an ignored
research reference, and is unnecessary for building a fresh repository clone.
The tested original coagulation file is included under `tests/reference/`.
There is no LES solver or GABLS1 case in this extracted project.

No JAX numerical implementation is included yet. Port individual processes
against the process tests and Fortran outputs, keeping the state's separate
number/volume arrays and enabling JAX float64 on CPU.
