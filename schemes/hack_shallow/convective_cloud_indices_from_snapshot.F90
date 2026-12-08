! ** This module is not for production runs **
!
! Snapshot-validation shim: recover the integer all-convection cloud
! top/base level indices from their real-valued snapshot copies (CAM's
! snapshot writer records pbuf fields CLDTOP/CLDBOT as reals).
! Production suites connect convect_shallow_sum_to_deep's integer
! outputs directly.
module convective_cloud_indices_from_snapshot
  implicit none
  private

  public :: convective_cloud_indices_from_snapshot_run

contains

!> \section arg_table_convective_cloud_indices_from_snapshot_run Argument Table
!! \htmlinclude arg_table_convective_cloud_indices_from_snapshot_run.html
  subroutine convective_cloud_indices_from_snapshot_run(ncol, cldtop_real, cldbot_real, &
                  cnt, cnb, errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: cldtop_real(:)  ! (ncol) cloud-top level index, real-carried
    real(kind_phys),  intent(in)  :: cldbot_real(:)  ! (ncol) cloud-base level index, real-carried
    integer,          intent(out) :: cnt(:)
    integer,          intent(out) :: cnb(:)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    cnt(:ncol) = nint(cldtop_real(:ncol))
    cnb(:ncol) = nint(cldbot_real(:ncol))

  end subroutine convective_cloud_indices_from_snapshot_run

end module convective_cloud_indices_from_snapshot
