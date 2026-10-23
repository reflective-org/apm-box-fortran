# Equations and numerical methods

The numerical baseline is the sulfate process subset of GEOS-Chem 14.8.0 APM,
at commit `a4551f9442183bb572b23e9c2d362e2d34420d3a`.

## State, units, and grid

The state contains number concentration $N_i$ (#/cm³), dry sulfate-equivalent
particle volume $V_i$ (cm³/cm³), and sulfuric-acid vapor $C$ (#/cm³).
The original 40-bin `BINSULF` grid supplies pivot volumes $v_i$ and dry radii.
The minimum radius is 0.6 nm. The initial volume ratio is 1.6, increasing above
a 45 nm radius by a factor of 1.15 per bin, capped at 8. The original sphere
volume uses pi = 3.1416; the other process constants retain their upstream values.

Number and volume are independent prognostic arrays. Initialize
$V_i=N_i v_i$ using the exposed bin volumes in cm³, then carry both arrays.
Neither a constant air-volume scaling nor a transport operator is applied.
There are no spatial boundary conditions.

The molecular dry volume is $v_m=96/(N_A\rho_s)$ cm³, with upstream
$N_A=6.022\times10^{23}$ mol⁻¹ and sulfate density 1.7 g/cm³ (the original
default-real literal is preserved). Thus the checked sulfate-equivalent budget is

$$B=C+\frac{\sum_i V_i}{v_m},\qquad B(t)=B(0)+Pt,$$

where $P$ is prescribed vapor production in molecules/cm³/s. The value 96 is
the upstream sulfate-equivalent molar mass, not the molecular mass of H₂SO₄.
Use $V_i\rho_s\times10^3$ to convert particle volume concentration to kg/m³.

## Prescribed water and conditions

The wet/dry radius ratio $g\ge1$ is prescribed and constant during a call:
$r_{i,w}=g r_{i,d}$ and
$\rho_w=\rho_s/g^3+\rho_{water}(1-1/g^3)$, with water density 1 g/cm³.
These are the sulfate-only limits of the upstream radius/density expressions.
RH independently enters the nucleation lookup. The driver does not solve water
equilibrium or gas chemistry. Temperature is K, pressure supplied to growth is
Pa, and pressure supplied to coagulation is mb, converted by a factor of 0.01.

## Condensation and bin transfer

The unmodified `APM_GROW` acid branch calculates uptake coefficients $\beta_i$
from gas speed, diffusion, wet radii, the original transition correction, and
bin number. With the box's zero within-substep source and no other aerosol sink,

$$C_1=C_0\exp(-h\sum_i\beta_i),\quad
\Delta V_i=v_m(C_0-C_1)\frac{\beta_i}{\sum_j\beta_j}.$$

The acid branch has no evaporation. It returns without growth when
$C/10^4<1.2$. The driver skips the routine for an empty aerosol population,
avoiding its zero-sink STOP. Prescribed production is applied separately.

`APM_MOVEBIN` redistributes grown particles between bounding pivot volumes,
using the original number and volume fractions. Interior transfer conserves
number and volume to numerical precision. For volumes outside the represented
range, the endpoint receives the mass and number is rescaled to its pivot.
The source's small floors and default-real literals are retained. Consequently,
stored number and volume can differ slightly from exact pivot consistency;
reconstructing volume from number between calls loses this information.

## Coagulation

The kernel is read from the original six-dimensional table in cm³/s, indexed
by two radii, two densities, temperature, and pressure. The original routine
uses nearest-grid selection and bounds its indices. Table values remain
single precision, promoted to double for calculations, as upstream.

`BINSULF` constructs symmetric mass-partition fractions $f_{jki}$ for the
combined volume of colliding particles. The original sequential semi-implicit
update is retained:

$$V_i^{n+1}=\frac{V_i^n+h\sum_{j=1}^{i}\sum_{k=1}^{i-1}
K_{jk}N_j^n V_k^{n+1}f_{jki}}
{1+h\sum_j K_{ji}N_j^n(1-f_{iji})}.$$

Number is then diagnosed as $N_i=V_i/v_i$. Products above the upper grid pivot
retain their volume in the last bin. This conserves volume but does not resolve
the true number of particles growing beyond the grid.

## Nucleation

The unchanged `YUJTIMN1` interpolates the original table and returns BHN,
BIMN, THN, and TIMN. The selected returned rate is used directly. Rates depend
on vapor, RH, temperature, ionization, ammonia, and aerosol surface area;
the surface area is $\sum_i4\pi r_{i,w}^2N_i$ converted to µm²/cm³.
Critical radii returned by the lookup are not used to redefine the injection
size: the upstream first-bin injection convention is retained.

Nucleation is zero at or below $C=5\times10^5$ cm⁻³, matching the GEOS-Chem
driver threshold. For a substep $h$:

$$\Delta N_1=Jh,\quad\Delta V_1=Jh\,v_1,\quad
\Delta C=-Jh\,v_1/v_m.$$

The step is limited to 500 new particles/cm³ and 10% of available vapor per
nucleation substep. Rates and surface area are reevaluated each substep.
The vapor limit replaces the upstream host's 180-second minimum substep and
negative-vapor reset, so a closed box retains its mass budget. The conversion
uses the growth routine's $N_A$ consistently instead of the slightly different
value 6.02252e23 used in the upstream host's nucleation conversion.

## Process order and time integration

Each public step applies the prescribed vapor increment $P\Delta t$ first.
It then applies nucleation, condensation with bin transfer, and coagulation,
in that order, within each nucleation-limited substep. A disabled process makes
no state update. Condensation and coagulation use the caller's time step when
nucleation is disabled. This is first-order process splitting, not the complete
GEOS-Chem host scheduling or its delayed coagulation counters. Refine the outer
step for intercomparison accuracy; the tests verify refinement for individual
processes and the coupled system.
