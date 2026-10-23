! Test-only C bindings to the original GEOS-Chem process routines.
module reference_driver
  use iso_c_binding
  use apm_box_constants
  use apm_init_mod, only: initialize_bins, data_dir_1x1, rdry, vdry
  use apm_coag_mod
  use apm_grow_mod
  implicit none
contains
  subroutine reference_initialize(path, length) bind(C)
    character(c_char) :: path(*)
    integer(c_int), value :: length
    integer :: i
    data_dir_1x1=''
    do i=1,length
      data_dir_1x1(i:i)=path(i)
    end do
    call initialize_bins()
    call readck6dtable()
  end subroutine reference_initialize

  subroutine reference_process(number, volume, acid, dt, temp, pressure, growth, process) bind(C)
    real(c_double), intent(inout) :: number(nso4), volume(nso4), acid
    real(c_double), value :: dt, temp, pressure, growth
    integer(c_int), value :: process
    real(dp) :: radius(nso4), density, t,p,h,mw,other,sink,source
    integer :: itype, kind
    radius=rdry*100.d0*growth
    density=densulf/growth**3+1.d0-1.d0/growth**3
    t=temp; h=dt
    if (process==1) then
      p=pressure*0.01d0; itype=1
      call apm_coag(itype,nso4,t,p,h,radius,density,number,volume)
    else
      p=pressure; kind=1; mw=96.d0; other=0.d0; sink=0.d0; source=0.d0
      call apm_grow(kind,nso4,t,p,acid,source,sink,h,number,volume,radius,other,mw)
      call apm_movebin(nso4,number,volume)
    end if
  end subroutine reference_process
end module reference_driver
