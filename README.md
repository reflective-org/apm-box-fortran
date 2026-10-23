# APM Fortran box model

Standalone sulfate aerosol coagulation, H₂SO₄ condensation, and nucleation
extracted from Fangqun Yu and Gan Luo's
[GEOS-Chem APM](https://github.com/geoschem/geos-chem/tree/14.8.0/APM).
Each process can be switched independently. The numerical kernels run in
Fortran; Python provides configuration, array marshalling, and CSV output.
This is the Fortran reference for a subsequent Python/JAX port.

The source is pinned to GEOS-Chem **14.8.0**, commit
`a4551f9442183bb572b23e9c2d362e2d34420d3a`. Growth and nucleation interpolation
are unchanged upstream files. The coagulation module retains its sulfate
solver and kernel lookup, with other aerosol populations removed.

## Build and run

Requires GNU Fortran, Make, Python 3.11+, and `uv`. Run from the repository root:

```sh
uv venv .venv
uv pip install -e '.[dev]'
.venv/bin/python scripts/fetch_apm_data.py
make
.venv/bin/python -m les.cases.apm_intercomparison all
.venv/bin/pytest -q
```

The data helper downloads **402,414,213 bytes** of pinned nucleation and
coagulation tables and verifies upstream MD5 checksums. The tables and compiled
library are excluded from Git. No GEOS-Chem installation, meteorology archive,
NetCDF library, or gas-chemistry solver is required.

Run an individual process by replacing `all` with `coagulation`, `condensation`,
or `nucleation`; `none` checks the disabled-process control. Edit conditions,
duration, time step, and initial aerosol parameters in
[les/config/apm_intercomparison.py](les/config/apm_intercomparison.py).
Outputs are `runs/<process>/summary.csv` and `distribution.csv`.
The upstream routines print their initialization information once per process.

For bounds checks and floating-point traps:

```sh
make debug
.venv/bin/pytest -q
```

Return to the optimized build with `make clean && make`.

## Intercomparison interface

```python
from dataclasses import replace
from les.config.apm_intercomparison import CONDITIONS, DT_S, INITIAL_ACID_CM3
from les.cases.apm_intercomparison import initial_number
from les.physics.apm.box import APM

model = APM()
state = model.state(initial_number(model), INITIAL_ACID_CM3)
conditions = replace(CONDITIONS, wet_growth_factor=1.0)
state = model.step(state, DT_S, conditions,
                   processes=("condensation", "coagulation"), mechanism="TIMN")
```

Carry `state` between calls: it contains **both number and dry particle volume
per bin**, plus sulfuric-acid vapor. Reconstructing volume from number at each
step discards upstream remapping information. The grid has 40 bins and is
available as `model.radius_m` and `model.volume_cm3` (single-particle volume).
`state.volume_cm3_cm3` contains total dry volume in each bin.

`model.rates(acid_cm3, area_um2_cm3, conditions)` returns BHN, BIMN, THN, and
TIMN rates. `model.kernel(conditions)` returns the coagulation kernel in cm³/s.
The C bindings in [apm_box.F90](les/physics/apm/apm_box.F90) expose the same
Fortran backend for other drivers.

## Verified behavior

**26 tests pass** in optimized and debug builds on macOS arm64 with GNU
Fortran 16.1. Tests include direct upstream Fortran comparisons, conservation,
positivity, monodisperse initial coagulation loss, nucleation mechanism
selection and depletion, empty boxes, switches, and time-step refinement.

The 600-second demonstration uses 1-second steps, 278 K, 101325 Pa, 50% RH,
prescribed wet/dry radius ratio 1, initial number 1000 cm⁻³, initial H₂SO₄
10⁷ cm⁻³, and no vapor source:

| Processes | Final number (cm⁻³) | Final H₂SO₄ (cm⁻³) | Maximum sampled relative budget error |
| --- | ---: | ---: | ---: |
| None | 1000.000000 | 10000000.0 | 0 |
| Coagulation | 999.247578 | 10000000.0 | 1.34 × 10⁻¹⁵ |
| Condensation | 1000.000000 | 7889185.3 | 6.94 × 10⁻¹⁴ |
| Nucleation | 1000.748950 | 9999992.8 | 1.22 × 10⁻¹⁶ |
| All three | 999.635556 | 7889395.3 | 6.48 × 10⁻¹⁴ |

Full values and the tested environment are in [docs/validation.json](docs/validation.json).
These are process verification results, not validation against observations.

## Scope and provenance

One sulfate/H₂SO₄ population is evolved, with prescribed temperature, pressure,
RH, ammonia, ionization, and wet growth factor. The model uses APM's
96 g/mol sulfate-equivalent mass convention. Water is not prognosed, and the
default wet growth factor is 1 even when RH is nonzero. See
[numerics](docs/numerics.md), [assumptions](docs/assumptions-and-caveats.md),
[architecture](docs/architecture.md), and [changes](docs/CHANGELOG.md).

The retained upstream license and attribution are in [LICENSE.txt](LICENSE.txt)
and [AUTHORS.geos-chem.txt](AUTHORS.geos-chem.txt). Source/table hashes are in
`inputs/apm-source.json` and `inputs/apm-tables.json`; extraction details are in
[the upstream notice](les/physics/apm/upstream/NOTICE.md). The original
[source investigation](docs/source-discovery.md) is preserved as a historical record.
