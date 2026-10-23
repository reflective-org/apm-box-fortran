# APM source discovery and box-model assessment

Historical discovery record. The subsequent sulfate-only extraction is now
implemented; see the current [README](../README.md), [numerics](numerics.md),
and [validation record](validation.json). Statements below about work not yet
performed refer to the initial source-discovery stage.

Checked 2026-10-22. Scope: locate usable APM source and assess the GEOS-Chem
fallback before changing numerical code.

## Findings

- Official public source: [GEOS-Chem APM directory](https://github.com/geoschem/geos-chem/tree/14.8.0/APM).
  [The official guide](https://geos-chem.readthedocs.io/en/stable/geos-chem-shared-docs/supplemental-guides/apm-guide.html)
  attributes APM to Fangqun Yu and Gan Luo.
- No standalone repository was found through GitHub repository search, web
  searches, Yu's university profile, or his current personal website. This is
  a search result, not proof that no public distribution exists.
- A standalone lineage exists: [Yu and Luo (2009)](https://doi.org/10.5194/acp-9-7691-2009)
  describe APM as a standalone box model. [Mao et al. (2021)](https://doi.org/10.1029/2020JD034427)
  describe BOXMOX–APM, coupling gas chemistry with APM for ship plumes; its
  availability statement does not provide a coupled-source download.
- [Mao et al. (2025)](https://doi.org/10.1029/2025JD044021) distinguish a
  comprehensive kinetic APM from the simplified APM coupled to 3-D models.
  Extracting GEOS-Chem APM would produce a box implementation of the latter;
  it would not reconstruct the comprehensive charged-particle model.
- [Wei et al. (2021)](https://doi.org/10.5194/gmd-14-4411-2021) acknowledge
  receiving the original APM box code and link an
  [IAP-AACM/SGPF archive](https://doi.org/10.5281/zenodo.4383361). The archive
  could not be inspected here, so it is an unverified lead, not an alternative
  source selected for this project.
- Yu's [current website](https://sites.google.com/view/fangqun-yu) lists
  `fyu@albany.edu`. Requesting the standalone APM or BOXMOX–APM code and its
  matching tables could save extraction work. No message has been sent.

## Retrieved source

Repository: `https://github.com/geoschem/geos-chem`.
Latest stable release verified through GitHub's releases API:
[14.8.0](https://github.com/geoschem/geos-chem/releases/tag/14.8.0),
published 2026-09-15.

Local checkout: `inputs/geos-chem-14.8.0/`.
Commit: `a4551f9442183bb572b23e9c2d362e2d34420d3a`.
The checkout is shallow, detached at the release, and has no tracked changes.
The `KPP/standalone` submodule was not initialized. This is the science
codebase, not a full GCClassic installation with its dependencies.

Reproduce from the workspace root:

```sh
gh repo clone geoschem/geos-chem inputs/geos-chem-14.8.0 -- --depth 1 --branch 14.8.0
git -C inputs/geos-chem-14.8.0 rev-parse HEAD
git -C inputs/geos-chem-14.8.0 status --short
```

Retain upstream `LICENSE.txt`, authorship, and applicable third-party notices
when extracting code.

## Extraction boundary observed in source

All paths below are relative to the upstream checkout.

| File | Role and consequence for extraction |
| --- | --- |
| `APM/apm_phys_mod.F` | `APM_PHYS` advances local microphysics using scalar conditions and particle arrays. Best candidate for the box entry point, but it also includes activation, optics, and diagnostics. |
| `APM/apm_grow_mod.F` | Growth and bin redistribution routines. |
| `APM/apm_coag_mod.F90` | Coagulation, scavenging, and kernel-table loading. |
| `APM/apm_TIMN_mod.F`, `apm_ATHN_mod.F` | Lookup-table nucleation mechanisms. |
| `APM/apm_init_mod.F` | Bin setup, settings, allocation, and table reads. `APM_NTRACERS` also depends on GEOS-Chem chemistry state and species IDs. |
| `GeosCore/apm_driv_mod.F90` | Converts GEOS-Chem state into local inputs, calls `APM_PHYS`, and transfers results back. Also handles thermodynamics and many host diagnostics. |
| `run/shared/input.apm`, `apm_tmp.dat` | Upstream settings and flags; reference material for translating controls into this project's configuration modules. |
| `APM/CMakeLists.txt` | Builds a static library linked to `GeosUtil`; copying only this directory does not give an independent executable. |

The release source sets 40 secondary-particle bins, 20 sea-salt bins, 15 dust
bins, and 15 bins each for BC and OC in `APM_NTRACERS`. Some overview
documentation describes carbonaceous modes instead; use the pinned code when
defining the extracted state.

The driver supplies temperature, pressure, air density, humidity, ionization,
ammonia, sulfuric acid and organic-vapor concentrations/production, aerosol
mass, and cloud-related quantities. Audit units and input/output behavior
against the call site before designing a wrapper; declarations generally lack
Fortran `INTENT` annotations. Nitrate/ammonium partitioning and gas-phase
production supplied by the host need explicit box-model treatment.

## External data verified

Lookup tables are outside the Git repository. Anonymous AWS listing succeeded:

```sh
aws s3 ls s3://geos-chem/CHEM_INPUTS/APM_data_201906/ --recursive --summarize --no-sign-request
```

The listing contained 24 objects totaling 551,520,767 bytes, including
`APMTABLES/`, `TIMN_TROP201706/`, `YCK140609/`, and optical tables.
The tables have not been downloaded or tested with a model run.
`DATA_DIR_1x1` is the upstream variable name; this release's data bucket stores
the dataset under `CHEM_INPUTS/`.

Some optional branches request additional files not present in that listing,
including `ATHN20150328/` and `FSOGagMHC9DHDC.dat`. Do not claim those branches
are supported without obtaining their data. Their controlling flags are off
in the supplied `input.apm`/`apm_tmp.dat` defaults.

## Recommended implementation and verification

Recommendation: preserve the upstream Fortran algorithms first. A direct JAX
rewrite would require separate numerical equivalence validation. Before coding,
settle whether the target is the simplified GEOS-Chem microphysics or the
comprehensive kinetic version, and whether gas chemistry is prescribed or solved.

1. Separate bin/table initialization from host species registration and expose
   the local particle state. Verify: compile the selected dependency set and
   load all tables needed by the selected processes.
2. Add one box step using prescribed meteorology and vapor production, with
   explicit units and a documented thermodynamic closure. Verify: compare one
   identical local state through the upstream call and extracted call.
3. Add a runnable case and process checks. Verify: positivity, closed-system
   mass budgets, coagulation number loss, growth/bin transfer, nucleation
   budgets, and time-step convergence. Report tolerances and measured errors.

Future authored physics, constants, and case code should follow the requested
`les/physics/`, `les/config/`, and `les/cases/` layout. Keep upstream reference
source under `inputs/`. No LES package, venv, tests, or GABLS1 case existed in
this initially empty workspace; no numerical changes or simulation validation
were performed during source discovery.
