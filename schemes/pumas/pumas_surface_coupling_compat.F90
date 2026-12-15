module pumas_surface_coupling_compat
! Provide the PUMAS stratiform surface snow flux under the
! microphysics-agnostic name consumed by set_surface_coupling_vars.
! In CAM's micro_pumas_cam, snow_pcw = preci and snow_sed = 0,
! so the stratiform snow + cloud ice surface flux equals preci exactly.

  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: pumas_surface_coupling_compat_run

contains

!> \section arg_table_pumas_surface_coupling_compat_run Argument Table
!! \htmlinclude pumas_surface_coupling_compat_run.html
  subroutine pumas_surface_coupling_compat_run(preci, snow_str, errmsg, errcode)
    real(kind_phys),  intent(in)  :: preci(:)    ! lwe large scale snowfall rate at surface [m s-1]
    real(kind_phys),  intent(out) :: snow_str(:) ! snow and cloud ice precipitation rate at surface due to microphysics [m s-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errcode

    errmsg = ''
    errcode = 0

    snow_str(:) = preci(:)

  end subroutine pumas_surface_coupling_compat_run

end module pumas_surface_coupling_compat
