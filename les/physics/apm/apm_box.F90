! Standalone sulfate-process driver; no GEOS-Chem state or chemistry objects.
module apm_box
  use iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apm_box_constants
  use apm_init_mod, only: initialize_bins, rdry, vdry, data_dir_1x1
  use apm_grow_mod, only: apm_grow, apm_movebin
  use apm_coag_mod, only: apm_coag, readck6dtable, ycoagkern_table
  use apm_timn_mod, only: readjtimn, yujtimn1
  implicit none
  logical :: initialized = .false.
contains
  subroutine apm_initialize(path, length) bind(C)
    character(c_char), intent(in) :: path(*)
    integer(c_int), value :: length
    integer :: i
    if (initialized) return
    data_dir_1x1 = ''
    do i=1,length
      data_dir_1x1(i:i) = path(i)
    end do
    call initialize_bins()
    call readck6dtable()
    call readjtimn(data_dir_1x1)
    initialized = .true.
  end subroutine apm_initialize

  subroutine apm_grid(radius, volume, molecular_volume) bind(C)
    real(c_double), intent(out) :: radius(nso4), volume(nso4)
    real(c_double), intent(out) :: molecular_volume
    radius = rdry
    volume = vdry*m3_to_cm3
    molecular_volume = molecule_volume
  end subroutine apm_grid

  subroutine apm_rates(acid, rh, temperature, ions, area, ammonia, rates) bind(C)
    real(c_double), value :: acid, rh, temperature, ions, area, ammonia
    real(c_double), intent(out) :: rates(4)
    real(dp) :: radii(4), a, h, t, q, s, b
    rates = 0._dp
    if (acid <= acid_nucleation_threshold) return
    a=acid; h=rh; t=temperature; q=ions; s=area; b=ammonia
    call yujtimn1(a,h,t,q,s,b,rates(1),rates(2),rates(3),rates(4), &
                 radii(1),radii(2),radii(3),radii(4))
  end subroutine apm_rates

  subroutine apm_kernel(temperature, pressure, growth, kernel) bind(C)
    real(c_double), value :: temperature, pressure, growth
    real(c_double), intent(out) :: kernel(nso4,nso4)
    real(dp) :: density, radius(nso4), t, p
    integer :: i,j
    call wet_properties(growth, radius, density)
    t=temperature; p=pressure*pa_to_mb
    do j=1,nso4
      do i=1,j
        call ycoagkern_table(radius(i),density,radius(j),density,t,p,kernel(i,j))
        kernel(j,i)=kernel(i,j)
      end do
    end do
  end subroutine apm_kernel

  subroutine wet_properties(growth, radius, density)
    real(dp), intent(in) :: growth
    real(dp), intent(out) :: radius(nso4), density
    radius = rdry*m_to_cm*growth
    density = densulf/growth**3 + water_density*(1._dp-1._dp/growth**3)
  end subroutine wet_properties

  subroutine apm_step(number, volume, acid, dt, temperature, pressure, rh, ions, ammonia, growth, production, &
                      coagulation, condensation, nucleation, mechanism, nucleated, condensed, status) bind(C)
    real(c_double), intent(inout) :: number(nso4), volume(nso4), acid
    real(c_double), value :: dt, temperature, pressure, rh, ions, ammonia, growth, production
    integer(c_int), value :: coagulation, condensation, nucleation, mechanism
    real(c_double), intent(out) :: nucleated, condensed
    integer(c_int), intent(out) :: status
    real(dp) :: radius(nso4), density, rates(4)
    real(dp) :: left, h, j, area, added, old_volume, sink, other, mw, t, p, zero
    integer :: kind, itype
    status=0; nucleated=0._dp; condensed=0._dp
    if (.not.initialized) then
      status=1; return
    end if
    if (.not.all(ieee_is_finite(number)) .or. any(number<0._dp) .or. &
        .not.all(ieee_is_finite(volume)) .or. any(volume<0._dp) .or. &
        any((number==0._dp).and.(volume>0._dp)) .or. &
        .not.all(ieee_is_finite([acid,dt,temperature,pressure,rh,ions,ammonia,growth,production])) .or. &
        min(acid,dt,ions,ammonia,production)<0._dp .or. temperature<=0._dp .or. pressure<=0._dp .or. &
        rh<=0._dp .or. rh>=100._dp .or. growth<1._dp .or. mechanism<1 .or. mechanism>4) then
      status=2; return
    end if
    if (dt==0._dp) return
    ! Lie splitting: prescribed gas production, then N -> C -> coagulation.
    acid = acid + production*dt
    call wet_properties(growth, radius, density)
    left = dt
    do while (left>0._dp)
      h=left; j=0._dp
      if (nucleation/=0) then
        area=sum(4._dp*onepi*radius**2*number)*cm2_to_um2
        call apm_rates(acid,rh,temperature,ions,area,ammonia,rates)
        j=rates(mechanism)
        if (j>0._dp) then
          h=min(h,max_nucleation_increment/j, max_acid_fraction*acid*molecule_volume/(vdry(1)*m3_to_cm3*j))
        end if
      end if
      added=j*h
      number(1)=number(1)+added
      volume(1)=volume(1)+added*vdry(1)*m3_to_cm3
      acid=acid-added*vdry(1)*m3_to_cm3/molecule_volume
      nucleated=nucleated+added
      if (condensation/=0 .and. sum(number)>0._dp) then
        kind=1; mw=xmcond; t=temperature; p=pressure; zero=0._dp; sink=0._dp; other=0._dp
        old_volume=sum(volume)
        call apm_grow(kind,nso4,t,p,acid,zero,sink,h,number,volume,radius,other,mw)
        condensed=condensed+(sum(volume)-old_volume)/molecule_volume
        call apm_movebin(nso4,number,volume)
      end if
      if (coagulation/=0 .and. sum(number)>0._dp) then
        itype=1; t=temperature; p=pressure*pa_to_mb
        call apm_coag(itype,nso4,t,p,h,radius,density,number,volume)
      end if
      left=left-h
    end do
  end subroutine apm_step
end module apm_box
