# Assumptions and caveats

- The user-selected scope is a single sulfate/H₂SO₄ population with coagulation,
  condensation, and nucleation. It uses the simplified APM from GEOS-Chem, not
  Yu's comprehensive kinetic charged-particle model.
- Temperature, pressure, RH, ionization, ammonia, vapor production, and the
  wet/dry radius ratio are prescribed. The default radius ratio is 1: RH affects
  nucleation, while particles remain dry unless another ratio is supplied.
  There is no water-equilibrium solve or ammonia depletion.
- The 96 g/mol sulfate-equivalent convention and 1.7 g/cm³ dry density follow
  upstream growth. Interpret mass budgets consistently when comparing models
  using 98 g/mol H₂SO₄ or solution-dependent density.
- Acid condensation is irreversible and has the upstream low-concentration
  cutoff. The organic branch remains in the unchanged source file but is not
  exposed. There are no other particle populations, emission distributions,
  deposition, transport, cloud activation, optics, or chemistry.
- Both number and volume must persist. Remapping's default-real literals produce
  small differences from exact pivot consistency. This extraction preserves
  them rather than imposing a reconstruction at every step.
- The finite grid uses mass-conserving endpoint treatment, which changes number
  for particles outside the pivot range. Limit interpretation near those edges.
  Upstream tiny positive floors can add negligible volume to otherwise empty
  bins when a process is called.
- TIMN table axes cover 190–304 K, RH 0.5–99.5%, acid 5e5–5e9 cm⁻³,
  ammonia 1e5–1e12 cm⁻³, and ionization approximately 0–100 pairs/cm³/s.
  Most inputs are silently bounded by the original interpolation routine.
  Nucleation is disabled by the driver below the acid threshold. The surface
  area table has points at 20 and 200 µm²/cm³; upstream surface-area clamping
  is disabled, so it extrapolates beyond those points. Do not equate finite
  extrapolated results with validation outside the tabulated domain.
- The coagulation table uses nearest-grid selection, including 20 K temperature
  increments, 0.8 g/cm³ density increments, and pressure/radius grids. It does
  not smoothly interpolate with all prescribed conditions.
- The box driver applies production before process splitting and subcycles for
  nucleation vapor depletion. It does not reproduce GEOS-Chem's full host
  scheduling. Outer time-step convergence remains necessary.
- Legacy lookup/module state is shared within a process; concurrent threads
  are unsupported. Separate states can be advanced sequentially or in separate
  worker processes.
- Verification covers source parity and process invariants on the tested macOS
  compiler. Linux build support is provided but has not yet been exercised here.
  These checks do not establish observational validation or physical validity
  outside the lookup domains.
