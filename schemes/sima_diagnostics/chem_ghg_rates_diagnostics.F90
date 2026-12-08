module chem_ghg_rates_diagnostics
!---------------------------------------------------------------------
! History output of the prescribed greenhouse gas loss rates (CAM
! mo_ghg_chem's GHG_*_R fields), written after chem_ghg_rates has
! filled the reaction rate rows. GHG_H2O_R is provided only when the
! Lyman-alpha dataset is active: CAM declares it whenever ghg
! chemistry is on but only ever writes it then.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_ghg_rates_diagnostics_init
  public :: chem_ghg_rates_diagnostics_run

  logical :: active = .false.
  logical :: lyman_alpha = .false.
  integer :: n2o_rxt = 0, ch4_rxt = 0, cfc11_rxt = 0, cfc12_rxt = 0
  integer :: lyman_alpha_rxt = 0

contains

!> \section arg_table_chem_ghg_rates_diagnostics_init Argument Table
!! \htmlinclude chem_ghg_rates_diagnostics_init.html
  subroutine chem_ghg_rates_diagnostics_init( errmsg, errflg )
    use cam_history,        only: history_add_field
    use chem_mechanism_mod, only: mech
    use chem_ghg_rates,     only: chem_ghg_rates_is_active, chem_ghg_rates_lyman_alpha_active

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! chem_ghg_rates precedes this scheme in the suite, so its init has
    ! already resolved the mechanism's loss reactions and read the datasets.
    active      = chem_ghg_rates_is_active()
    lyman_alpha = chem_ghg_rates_lyman_alpha_active()
    if( .not. active ) return

    n2o_rxt         = mech%rxt_ndx( 'n2o_loss' )
    ch4_rxt         = mech%rxt_ndx( 'ch4_loss' )
    cfc11_rxt       = mech%rxt_ndx( 'cfc11_loss' )
    cfc12_rxt       = mech%rxt_ndx( 'cfc12_loss' )
    lyman_alpha_rxt = mech%rxt_ndx( 'lyman_alpha' )

    call history_add_field( 'GHG_CFC11_R', 'prescribed cfc11 loss rate for ghg chem', 'lev', 'inst', '1/sec' )
    call history_add_field( 'GHG_CFC12_R', 'prescribed cfc12 loss rate for ghg chem', 'lev', 'inst', '1/sec' )
    call history_add_field( 'GHG_N2O_R',   'prescribed n2o loss rate for ghg chem',   'lev', 'inst', '1/sec' )
    call history_add_field( 'GHG_CH4_R',   'prescribed ch4 loss rate for ghg chem',   'lev', 'inst', '1/sec' )
    if( lyman_alpha ) then
      call history_add_field( 'GHG_H2O_R', 'prescribed h2o loss rate for ghg chem',   'lev', 'inst', '1/sec' )
    end if

  end subroutine chem_ghg_rates_diagnostics_init

!> \section arg_table_chem_ghg_rates_diagnostics_run Argument Table
!! \htmlinclude chem_ghg_rates_diagnostics_run.html
  subroutine chem_ghg_rates_diagnostics_run( ncol, rate, errmsg, errflg )
    use cam_history, only: history_out_field

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: rate(:,:,:)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    call history_out_field( 'GHG_CFC11_R', rate(:ncol,:,cfc11_rxt) )
    call history_out_field( 'GHG_CFC12_R', rate(:ncol,:,cfc12_rxt) )
    call history_out_field( 'GHG_N2O_R',   rate(:ncol,:,n2o_rxt) )
    call history_out_field( 'GHG_CH4_R',   rate(:ncol,:,ch4_rxt) )
    if( lyman_alpha ) then
      call history_out_field( 'GHG_H2O_R', rate(:ncol,:,lyman_alpha_rxt) )
    end if

  end subroutine chem_ghg_rates_diagnostics_run

end module chem_ghg_rates_diagnostics
