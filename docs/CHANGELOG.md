# Changelog

## 2026-10-22

- Added a host-independent Fortran sulfate box with independently selectable
  coagulation, condensation, and BHN/BIMN/THN/TIMN nucleation. Retained original
  growth/remapping and nucleation lookup files; reduced coagulation to sulfate.
- Added a native C interface, Python array adapter, case configuration/CLI,
  and checksum-verified download of 15 required external table files.
- Preserved independent bin number and volume arrays after a repeated-growth
  check exposed volume loss from reconstructing volume from number.
- Replaced the host nucleation minimum-step/negative-vapor reset with
  budget-limited subcycling and consistent sulfate-equivalent conversion.
  Full equations and driver differences are in `docs/numerics.md`.
- Validation: 26 tests pass in optimized and bounds/FPE debug builds, including
  direct original-Fortran comparisons at three temperature/pressure/wet-size
  conditions, process budgets, positivity, nucleation selection/depletion,
  disabled controls, and refinement. All five 600-second cases run. Maximum
  sampled relative budget error is 6.94e-14; coupled final number is
  999.6355556 cm⁻³ and H₂SO₄ is 7,889,395.3 cm⁻³. See `validation.json`.

### Initial source investigation

- Retrieved unchanged GEOS-Chem 14.8.0 science source under
  `inputs/geos-chem-14.8.0/`, pinned to
  `a4551f9442183bb572b23e9c2d362e2d34420d3a`.
- Documented standalone APM search findings, local microphysics entry points,
  external table availability, and a proposed box-model verification sequence.
- Verification: release commit matches GitHub; upstream working tree is clean;
  public data listing succeeds. No executable or numerical results yet.
