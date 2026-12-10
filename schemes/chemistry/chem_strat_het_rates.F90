module chem_strat_het_rates
!---------------------------------------------------------------------
! Stratospheric heterogeneous reaction rate constants on sulfate/STS,
! NAT, and ice aerosols (via mo_strato_rates::ratecon_sfstrat).
!
! Runs after gas-phase rate constants and chem_strat_aerosol_sad.
! ratecon_sfstrat requires total HCl in vmr; afterward, vmr(:,:,hcl) is
! replaced with gas-phase hcl_gas for the gas-phase solver. Active only
! for mechanisms with stratospheric heterogeneous chemistry.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_strat_het_rates_init
  public :: chem_strat_het_rates_run

  logical :: active  = .false.
  integer :: hcl_ndx = 0

contains

!> \section arg_table_chem_strat_het_rates_init Argument Table
!! \htmlinclude chem_strat_het_rates_init.html
  subroutine chem_strat_het_rates_init( iulog, pver, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active
    use mo_strato_rates,    only: init_strato_rates, has_strato_chem

    integer,          intent(in)  :: iulog
    integer,          intent(in)  :: pver
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0
    active = .false.

    if( .not. chem_mechanism_is_active() ) return

    call init_strato_rates( pver, iulog )
    if( .not. has_strato_chem ) return

    hcl_ndx = mech%spc_ndx( 'HCL' )
    active  = .true.

  end subroutine chem_strat_het_rates_init

!> \section arg_table_chem_strat_het_rates_run Argument Table
!! \htmlinclude chem_strat_het_rates_run.html
  subroutine chem_strat_het_rates_run( ncol, pver, invariants, pmid, temperature, &
       radius_sulfate, sad_sulfate, sad_nat, sad_ice, h2ovmr, hcl_gas, vmr, rate, &
       gprob_n2o5, gprob_cnt_hcl, gprob_cnt_h2o, gprob_bnt_h2o, gprob_hocl_hcl, gprob_hobr_hcl, wtper, &
       errmsg, errflg )
    use chem_mechanism_mod, only: mech
    use mo_strato_rates,    only: ratecon_sfstrat

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: invariants(:,:,:)    ! [molecules cm-3]
    real(kind_phys),  intent(in)    :: pmid(:,:)            ! [Pa]
    real(kind_phys),  intent(in)    :: temperature(:,:)     ! [K]
    real(kind_phys),  intent(in)    :: radius_sulfate(:,:)  ! [cm]
    real(kind_phys),  intent(in)    :: sad_sulfate(:,:)     ! [cm2 cm-3]
    real(kind_phys),  intent(in)    :: sad_nat(:,:)         ! [cm2 cm-3]
    real(kind_phys),  intent(in)    :: sad_ice(:,:)         ! [cm2 cm-3]
    real(kind_phys),  intent(in)    :: h2ovmr(:,:)          ! gas-phase water vapor [mol mol-1]
    real(kind_phys),  intent(in)    :: hcl_gas(:,:)         ! gas-phase HCl [mol mol-1]
    real(kind_phys),  intent(inout) :: vmr(:,:,:)           ! mechanism order [mol mol-1]; HCl total in, gas out
    real(kind_phys),  intent(inout) :: rate(:,:,:)          ! reaction rate constants
    real(kind_phys),  intent(out)   :: gprob_n2o5(:,:)      ! reaction probabilities on the sulfate aerosol [1]
    real(kind_phys),  intent(out)   :: gprob_cnt_hcl(:,:)
    real(kind_phys),  intent(out)   :: gprob_cnt_h2o(:,:)
    real(kind_phys),  intent(out)   :: gprob_bnt_h2o(:,:)
    real(kind_phys),  intent(out)   :: gprob_hocl_hcl(:,:)
    real(kind_phys),  intent(out)   :: gprob_hobr_hcl(:,:)
    real(kind_phys),  intent(out)   :: wtper(:,:)           ! H2SO4 weight percent of the sulfate aerosol [percent]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    gprob_n2o5(:,:)     = 0._kind_phys
    gprob_cnt_hcl(:,:)  = 0._kind_phys
    gprob_cnt_h2o(:,:)  = 0._kind_phys
    gprob_bnt_h2o(:,:)  = 0._kind_phys
    gprob_hocl_hcl(:,:) = 0._kind_phys
    gprob_hobr_hcl(:,:) = 0._kind_phys
    wtper(:,:)          = 0._kind_phys

    if( .not. active ) return

    call ratecon_sfstrat( ncol, invariants(:ncol,:,mech%indexm), pmid(:ncol,:), temperature(:ncol,:), &
         radius_sulfate(:ncol,:), sad_sulfate(:ncol,:), sad_nat(:ncol,:), &
         sad_ice(:ncol,:), h2ovmr(:ncol,:), vmr(:ncol,:,:), rate(:ncol,:,:), &
         gprob_n2o5(:ncol,:), gprob_cnt_hcl(:ncol,:), gprob_cnt_h2o(:ncol,:), gprob_bnt_h2o(:ncol,:), &
         gprob_hocl_hcl(:ncol,:), gprob_hobr_hcl(:ncol,:), wtper(:ncol,:) )

    ! Switch HCl slot to gas-phase only for the gas-phase solver.
    vmr(:ncol,:,hcl_ndx) = hcl_gas(:ncol,:)

  end subroutine chem_strat_het_rates_run

end module chem_strat_het_rates
