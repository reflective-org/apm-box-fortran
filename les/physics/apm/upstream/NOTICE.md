# Upstream provenance

Source: https://github.com/geoschem/geos-chem/tree/14.8.0/APM

Commit: `a4551f9442183bb572b23e9c2d362e2d34420d3a`.
Original authors include Fangqun Yu and Gan Luo. Retain the repository-root
`LICENSE.txt`, `AUTHORS.geos-chem.txt`, and the source-file attribution.

- `apm_grow_mod.F` and `apm_TIMN_mod.F` are byte-identical upstream files.
- `apm_coag_mod.F90` removes `APM_COAGSCAV`, sea-salt/BC/OC selection branches,
  and their unused imports. `ITYPE` must be 1. The sulfate update, kernel lookup,
  and table reader are unchanged.
- `les/config/apm_init_mod.F90` supplies host-independent module data and the
  original `BINSULF` body, changing one continuation to free-form syntax. The
  source's default-real constants and mixed precision are intentionally retained.
- `tests/reference/apm_coag_mod.F90` is the full, byte-identical original module,
  compiled separately for the regression comparison.
- `les/config/apm_constants.F90` retains the numerical values of upstream
  constants used by these kernels. `les/physics/apm/apm_box.F90` is the new
  process driver, whose differences from GEOS-Chem orchestration are documented
  in `docs/numerics.md`.

File hashes are recorded in `inputs/apm-source.json`. Required lookup-table
hashes are copied from the public dataset's `.assets.md5` manifest. The data
helper fetches the 15 required files from `CHEM_INPUTS/APM_data_201906/` on the
official GEOS-Chem AWS bucket. It does not download optics or unrelated tables.
