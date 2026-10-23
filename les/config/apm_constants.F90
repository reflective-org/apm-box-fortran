! Constants follow GEOS-Chem 14.8.0 APM unless explicitly noted.
module apm_box_constants
  use iso_c_binding, only: c_double, c_int
  implicit none
  integer, parameter :: dp = c_double, nso4 = 40
  real(dp), parameter :: densulf = 1.7 ! g/cm3 (upstream default-real literal)
  real(dp), parameter :: onepi = 3.1415926d0, avg = 6.022d23
  real(dp), parameter :: bk = 1.3807d-16, rgas = 8.3144d7
  real(dp), parameter :: xmcond = 96.0_dp ! upstream sulfate-equivalent g/mol
  real(dp), parameter :: molecule_volume = xmcond/(avg*densulf) ! cm3
  real(dp), parameter :: m3_to_cm3 = 1.d6, m_to_cm = 100._dp
  real(dp), parameter :: pa_to_mb = 0.01_dp, cm2_to_um2 = 1.d8
  real(dp), parameter :: water_density = 1._dp
  ! Box-driver controls: tighten upstream nucleation depletion handling.
  real(dp), parameter :: acid_nucleation_threshold = 5.d5
  real(dp), parameter :: max_nucleation_increment = 500._dp ! #/cm3
  real(dp), parameter :: max_acid_fraction = 0.1_dp
end module apm_box_constants
