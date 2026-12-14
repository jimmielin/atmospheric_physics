module chem_rate_constants
!---------------------------------------------------------------------
! Mechanism-delegated reaction rate constant schemes:
!   chem_rate_constants        - temperature- and density-dependent rates
!   chem_rate_constants_adjust - fold invariant densities into thermal rates
!   chem_photolysis_adjust     - fold invariant densities into photolysis rates
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_rate_constants_run
  public :: chem_rate_constants_adjust_run
  public :: chem_photolysis_adjust_run

contains

!> \section arg_table_chem_rate_constants_run Argument Table
!! \htmlinclude chem_rate_constants_run.html
  subroutine chem_rate_constants_run( ncol, pver, temperature, invariants, rate, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: temperature(:,:)   ! [K]
    real(kind_phys),  intent(in)  :: invariants(:,:,:)  ! [molecules cm-3]
    real(kind_phys),  intent(out) :: rate(:,:,:)        ! rate constants, per-reaction units
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    rate(:,:,:) = 0._kind_phys
    call mech%setrxt_fn( ncol, pver, mech%nrxt, rate, temperature, invariants(:,:,mech%indexm) )

  end subroutine chem_rate_constants_run

  ! Fold invariant number densities into thermal reaction rate constants.
  ! Run after all user-defined rate schemes and before photolysis.
!> \section arg_table_chem_rate_constants_adjust_run Argument Table
!! \htmlinclude chem_rate_constants_adjust_run.html
  subroutine chem_rate_constants_adjust_run( ncol, pver, invariants, rate, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: invariants(:,:,:)  ! [molecules cm-3]
    real(kind_phys),  intent(inout) :: rate(:,:,:)
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    call mech%adjrxt_fn( ncol, pver, mech%nrxt, mech%ninv, rate, invariants, invariants(:,:,mech%indexm) )

  end subroutine chem_rate_constants_adjust_run

  ! Fold invariant number densities into photolysis rates (slots 1:nphot).
!> \section arg_table_chem_photolysis_adjust_run Argument Table
!! \htmlinclude chem_photolysis_adjust_run.html
  subroutine chem_photolysis_adjust_run( ncol, pver, invariants, rate, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: invariants(:,:,:)  ! [molecules cm-3]
    real(kind_phys),  intent(inout) :: rate(:,:,:)
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return
    if( mech%nphot < 1 ) return

    call mech%phtadj_fn( ncol, pver, mech%nphot, mech%ninv, rate(:,:,1:mech%nphot), &
                         invariants, invariants(:,:,mech%indexm) )

  end subroutine chem_photolysis_adjust_run

end module chem_rate_constants
