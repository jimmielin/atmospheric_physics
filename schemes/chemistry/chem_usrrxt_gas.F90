module chem_usrrxt_gas
!---------------------------------------------------------------------
! Non-Arrhenius gas-phase reaction rates: termolecular and
! pressure-dependent rates, H2O-dependent HO2+HO2 and SO3+H2O rates,
! thermal decompositions derived from tagged association reactions,
! and stratospheric O+O and Cl2O2+M rates. Absent tags are skipped.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_usrrxt_gas_init
  public :: chem_usrrxt_gas_run

  ! reaction indices, 0 when the mechanism lacks the reaction
  integer :: usr_O_O2_ndx = 0
  integer :: usr_O_O_ndx = 0
  integer :: usr_CL2O2_M_ndx = 0
  integer :: usr_SO3_H2O_ndx = 0
  integer :: usr_CO_OH_ndx = 0
  integer :: usr_PBZNIT_M_ndx = 0
  integer :: usr_HO2_HO2_ndx = 0
  integer :: usr_N2O5_M_ndx = 0
  integer :: usr_HNO3_OH_ndx = 0
  integer :: usr_HO2NO2_M_ndx = 0
  integer :: usr_CO_OH_b_ndx = 0
  integer :: usr_PAN_M_ndx = 0
  integer :: usr_CH3COCH3_OH_ndx = 0
  integer :: usr_MCO3_NO2_ndx = 0
  integer :: usr_MPAN_M_ndx = 0
  integer :: usr_XOOH_OH_ndx = 0
  integer :: usr_SO2_OH_ndx = 0
  integer :: usr_DMS_OH_ndx = 0

  ! tagged reactions the decomposition rates are derived from
  integer :: tag_NO2_NO3_ndx = 0
  integer :: tag_NO2_HO2_ndx = 0
  integer :: tag_CH3CO3_NO2_ndx = 0
  integer :: tag_MCO3_NO2_ndx = 0
  integer :: tag_CLO_CLO_M_ndx = 0
  integer :: tag_ACBZO2_NO2_ndx = 0

  ! water vapor: the H2O species vmr, else the H2O invariant density
  integer :: h2o_ndx = 0
  integer :: inv_h2o_ndx = 0

contains

!> \section arg_table_chem_usrrxt_gas_init Argument Table
!! \htmlinclude chem_usrrxt_gas_init.html
  subroutine chem_usrrxt_gas_init( errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    usr_O_O2_ndx         = mech%rxt_ndx( 'usr_O_O2' )
    usr_O_O_ndx          = mech%rxt_ndx( 'usr_O_O' )
    usr_CL2O2_M_ndx      = mech%rxt_ndx( 'usr_CL2O2_M' )
    usr_SO3_H2O_ndx      = mech%rxt_ndx( 'usr_SO3_H2O' )
    usr_CO_OH_ndx        = mech%rxt_ndx( 'usr_CO_OH' )
    usr_PBZNIT_M_ndx     = mech%rxt_ndx( 'usr_PBZNIT_M' )
    usr_HO2_HO2_ndx      = mech%rxt_ndx( 'usr_HO2_HO2' )
    usr_N2O5_M_ndx       = mech%rxt_ndx( 'usr_N2O5_M' )
    usr_HNO3_OH_ndx      = mech%rxt_ndx( 'usr_HNO3_OH' )
    usr_HO2NO2_M_ndx     = mech%rxt_ndx( 'usr_HO2NO2_M' )
    usr_CO_OH_b_ndx      = mech%rxt_ndx( 'usr_CO_OH_b' )
    usr_PAN_M_ndx        = mech%rxt_ndx( 'usr_PAN_M' )
    usr_CH3COCH3_OH_ndx  = mech%rxt_ndx( 'usr_CH3COCH3_OH' )
    usr_MCO3_NO2_ndx     = mech%rxt_ndx( 'usr_MCO3_NO2' )
    usr_MPAN_M_ndx       = mech%rxt_ndx( 'usr_MPAN_M' )
    usr_XOOH_OH_ndx      = mech%rxt_ndx( 'usr_XOOH_OH' )
    usr_SO2_OH_ndx       = mech%rxt_ndx( 'usr_SO2_OH' )
    usr_DMS_OH_ndx       = mech%rxt_ndx( 'usr_DMS_OH' )

    tag_NO2_NO3_ndx      = mech%rxt_ndx( 'tag_NO2_NO3' )
    tag_NO2_HO2_ndx      = mech%rxt_ndx( 'tag_NO2_HO2' )
    tag_CH3CO3_NO2_ndx   = mech%rxt_ndx( 'tag_CH3CO3_NO2' )
    tag_MCO3_NO2_ndx     = mech%rxt_ndx( 'tag_MCO3_NO2' )
    tag_ACBZO2_NO2_ndx   = mech%rxt_ndx( 'tag_ACBZO2_NO2' )
    tag_CLO_CLO_M_ndx    = mech%rxt_ndx( 'tag_CLO_CLO_M' )
    if( tag_CLO_CLO_M_ndx < 1 ) then
       tag_CLO_CLO_M_ndx = mech%rxt_ndx( 'tag_CLO_CLO' )
    end if
    if( tag_MCO3_NO2_ndx < 1 .and. usr_MCO3_NO2_ndx > 0 ) then
       tag_MCO3_NO2_ndx = usr_MCO3_NO2_ndx
    end if

    h2o_ndx     = mech%spc_ndx( 'H2O' )
    inv_h2o_ndx = mech%inv_ndx( 'H2O' )
    if( (usr_HO2_HO2_ndx > 0 .or. usr_SO3_H2O_ndx > 0) .and. h2o_ndx < 1 .and. inv_h2o_ndx < 1 ) then
       errflg = 1
       errmsg = 'chem_usrrxt_gas_init: usr_HO2_HO2 and usr_SO3_H2O need H2O as a species or an invariant'
       return
    end if

  end subroutine chem_usrrxt_gas_init

!> \section arg_table_chem_usrrxt_gas_run Argument Table
!! \htmlinclude chem_usrrxt_gas_run.html
  subroutine chem_usrrxt_gas_run( ncol, pver, temperature, h2ovmr, invariants, rate, &
                                   errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: temperature(:,:)   ! [K]
    real(kind_phys),  intent(in)    :: h2ovmr(:,:)        ! water vapor [mol mol-1]
    real(kind_phys),  intent(in)    :: invariants(:,:,:)  ! [molecules cm-3]
    real(kind_phys),  intent(inout) :: rate(:,:,:)        ! rate constants
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    real(kind_phys), parameter :: t0 = 300._kind_phys    ! reference temperature (K)

    integer  :: k
    real(kind_phys) :: m(ncol,pver)         ! total atm density (/cm^3)
    real(kind_phys) :: tinv(ncol)           ! 1/T
    real(kind_phys) :: tp(ncol)             ! 300/T
    real(kind_phys) :: exp_fac(ncol)        ! exponential factor (work array)
    real(kind_phys) :: ko(ncol)             ! low-pressure rate constant
    real(kind_phys) :: kinf(ncol)           ! high-pressure rate constant
    real(kind_phys) :: fc(ncol)             ! Fc factor
    real(kind_phys) :: term1(ncol)          ! work array
    real(kind_phys) :: term2(ncol)          ! work array

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    m(:,:) = invariants(:ncol,:,mech%indexm)

    level_loop: do k = 1, pver
      tinv(:) = 1._kind_phys / temperature(:ncol,k)
      tp(:)   = 300._kind_phys * tinv(:)

      ! o + o2 + m --> o3 + m (JPL15-10)
      if( usr_O_O2_ndx > 0 ) then
        rate(:,k,usr_O_O2_ndx) = 6.e-34_kind_phys * tp(:)**2.4_kind_phys
      end if

      ! o + o + m -> o2 + m
      if( usr_O_O_ndx > 0 ) then
        rate(:,k,usr_O_O_ndx) = 2.76e-34_kind_phys * exp( 720.0_kind_phys*tinv(:) )
      end if

      ! cl2o2 + m -> 2*clo + m (JPL15-10)
      if( usr_CL2O2_M_ndx > 0 ) then
        if( tag_CLO_CLO_M_ndx > 0 ) then
          ko(:) = 2.16e-27_kind_phys * exp( 8537.0_kind_phys* tinv(:) )
          rate(:,k,usr_CL2O2_M_ndx) = rate(:,k,tag_CLO_CLO_M_ndx)/ko(:)
        else
          rate(:,k,usr_CL2O2_M_ndx) = 0._kind_phys
        end if
      end if

      ! so3 + 2*h2o --> h2so4 + h2o (Lovejoy et al., JCP 1996; JPL 2011)
      if( usr_SO3_H2O_ndx > 0 ) then
        call comp_exp( exp_fac, 6540.0_kind_phys*tinv(:), ncol )
        if( h2o_ndx > 0 ) then
          fc(:) = 8.5e-21_kind_phys * m(:,k) * h2ovmr(:,k) * exp_fac(:)
        else
          fc(:) = 8.5e-21_kind_phys * invariants(:,k,inv_h2o_ndx) * exp_fac(:)
        end if
        rate(:,k,usr_SO3_H2O_ndx) = 1.0e-20_kind_phys * fc(:)
      end if

      ! n2o5 + m --> no2 + no3 + m (JPL15-10)
      if( usr_N2O5_M_ndx > 0 ) then
        if( tag_NO2_NO3_ndx > 0 ) then
          call comp_exp( exp_fac, -10840.0_kind_phys*tinv, ncol )
          rate(:,k,usr_N2O5_M_ndx) = rate(:,k,tag_NO2_NO3_ndx) * 1.724138e26_kind_phys * exp_fac(:)
        else
          rate(:,k,usr_N2O5_M_ndx) = 0._kind_phys
        end if
      end if

      ! hno3 + oh --> no3 + h2o
      if( usr_HNO3_OH_ndx > 0 ) then
        call comp_exp( exp_fac, 1335._kind_phys*tinv, ncol )
        ko(:) = m(:,k) * 6.5e-34_kind_phys * exp_fac(:)
        call comp_exp( exp_fac, 2199._kind_phys*tinv, ncol )
        ko(:) = ko(:) / (1._kind_phys + ko(:)/(2.7e-17_kind_phys*exp_fac(:)))
        call comp_exp( exp_fac, 460._kind_phys*tinv, ncol )
        rate(:,k,usr_HNO3_OH_ndx) = ko(:) + 2.4e-14_kind_phys*exp_fac(:)
      end if

      ! ho2no2 + m --> ho2 + no2 + m
      if( usr_HO2NO2_M_ndx > 0 ) then
        if( tag_NO2_HO2_ndx > 0 ) then
          call comp_exp( exp_fac, -10900._kind_phys*tinv, ncol )
          rate(:,k,usr_HO2NO2_M_ndx) = rate(:,k,tag_NO2_HO2_ndx) * exp_fac(:) / 2.1e-27_kind_phys
        else
          rate(:,k,usr_HO2NO2_M_ndx) = 0._kind_phys
        end if
      end if

      ! co + oh --> co2 + ho2 (combined branches, JPL19)
      if( usr_CO_OH_ndx > 0 ) then
        ko  (:)  = 6.9e-33_kind_phys * ( 298._kind_phys / temperature(:ncol,k) )**(2.1_kind_phys)
        kinf(:)  = 1.1e-12_kind_phys * ( 298._kind_phys / temperature(:ncol,k) )**(-1.3_kind_phys)

        term2(:) = (1 + (log10( ko(:)*m(:,k) / kinf(:) ))**2)**(-1)

        term1(:) = (kinf(:) * ko(:)*m(:,k)) / (kinf(:) + ko(:)*m(:,k)) * (0.6_kind_phys)**term2(:)

        rate(:ncol,k,usr_CO_OH_ndx) = term1(:) + 1.85e-13_kind_phys * exp(-65._kind_phys/temperature(:ncol,k)) &
                                    * (1._kind_phys - term1(:)/kinf(:))
      end if

      ! co + oh --> co2 + h (second branch JPL15-10, pre-Dec 2022 mechanisms)
      if( usr_CO_OH_b_ndx > 0 ) then
        kinf(:) = 2.1e+09_kind_phys * (temperature(:ncol,k)/ t0)**(6.1_kind_phys)
        ko(:)   = 1.5e-13_kind_phys

        term1(:) = ko(:) / ( (kinf(:) / m(:,k)) )
        term2(:) = ko(:) / (1._kind_phys + term1(:))

        term1(:) = log10( term1(:) )
        term1(:) = 1.0_kind_phys / (1.0_kind_phys + term1(:)*term1(:))

        rate(:ncol,k,usr_CO_OH_b_ndx) = term2(:) * (0.6_kind_phys)**term1(:)
      end if

      ! ho2 + ho2 --> h2o2 (H2O-dependent)
      if( usr_HO2_HO2_ndx > 0 ) then
        call comp_exp( exp_fac, 460._kind_phys*tinv, ncol )
        ko(:)   = 3.0e-13_kind_phys * exp_fac(:)
        call comp_exp( exp_fac, 920._kind_phys*tinv, ncol )
        kinf(:) = 2.1e-33_kind_phys * m(:,k) * exp_fac(:)
        call comp_exp( exp_fac, 2200._kind_phys*tinv, ncol )

        if( h2o_ndx > 0 ) then
           fc(:) = 1._kind_phys + 1.4e-21_kind_phys * m(:,k) * h2ovmr(:,k) * exp_fac(:)
        else
           fc(:) = 1._kind_phys + 1.4e-21_kind_phys * invariants(:,k,inv_h2o_ndx) * exp_fac(:)
        end if
        rate(:,k,usr_HO2_HO2_ndx) = (ko(:) + kinf(:)) * fc(:)
      end if

      ! mco3 + no2 -> mpan
      if( usr_MCO3_NO2_ndx > 0 ) then
        rate(:,k,usr_MCO3_NO2_ndx) = 1.1e-11_kind_phys * tp(:) / m(:,k)
      end if

      ! pan/mpan/pbznit + m thermal decompositions (JPL15-10)
      if( usr_PAN_M_ndx > 0 .or. usr_MPAN_M_ndx > 0 .or. usr_PBZNIT_M_ndx > 0 ) then
        call comp_exp( exp_fac, -14000._kind_phys*tinv, ncol )
        if( usr_PAN_M_ndx > 0 ) then
          if( tag_CH3CO3_NO2_ndx > 0 ) then
            rate(:,k,usr_PAN_M_ndx) = rate(:,k,tag_CH3CO3_NO2_ndx) * 1.111e28_kind_phys * exp_fac(:)
          else
            rate(:,k,usr_PAN_M_ndx) = 0._kind_phys
          end if
        end if

        if( usr_MPAN_M_ndx > 0 ) then
          if( tag_MCO3_NO2_ndx > 0 ) then
            rate(:,k,usr_MPAN_M_ndx) = rate(:,k,tag_MCO3_NO2_ndx) * 1.111e28_kind_phys * exp_fac(:)
          else
            rate(:,k,usr_MPAN_M_ndx) = 0._kind_phys
          end if
        end if

        if( usr_PBZNIT_M_ndx > 0 ) then
          if( tag_ACBZO2_NO2_ndx > 0 ) then
            rate(:,k,usr_PBZNIT_M_ndx) = rate(:,k,tag_ACBZO2_NO2_ndx) * 1.111e28_kind_phys * exp_fac(:)
          else
            rate(:,k,usr_PBZNIT_M_ndx) = 0._kind_phys
          end if
        end if
      end if

      ! xooh + oh -> h2o + oh
      if( usr_XOOH_OH_ndx > 0 ) then
        call comp_exp( exp_fac, 253._kind_phys*tinv, ncol )
        rate(:,k,usr_XOOH_OH_ndx) = temperature(:ncol,k)**2._kind_phys * 7.69e-17_kind_phys * exp_fac(:)
      end if

      ! ch3coch3 + oh -> ro2 + h2o
      if( usr_CH3COCH3_OH_ndx > 0 ) then
        call comp_exp( exp_fac, -2000._kind_phys*tinv, ncol )
        rate(:,k,usr_CH3COCH3_OH_ndx) = 3.82e-11_kind_phys * exp_fac(:) + 1.33e-13_kind_phys
      end if

      ! DMS + OH --> 0.5*SO2 (JPL15-10, [O2] = 0.21*[M])
      if( usr_DMS_OH_ndx > 0 ) then
        call comp_exp( exp_fac, 3644._kind_phys*tinv, ncol )
        ko(:) = 1._kind_phys + 1.05e-5_kind_phys * exp_fac * 0.21_kind_phys
        call comp_exp( exp_fac, 5376._kind_phys*tinv, ncol )
        rate(:,k,usr_DMS_OH_ndx) = 8.2e-39_kind_phys * exp_fac * m(:,k) * 0.21_kind_phys / ko(:)
      end if

      ! SO2 + OH --> SO4
      if( usr_SO2_OH_ndx > 0 ) then
        fc(:) = 3.0e-31_kind_phys *(300._kind_phys*tinv(:))**3.3_kind_phys
        ko(:) = fc(:)*m(:,k)/(1._kind_phys + fc(:)*m(:,k)/1.5e-12_kind_phys)
        rate(:,k,usr_SO2_OH_ndx) = ko(:)*.6_kind_phys**(1._kind_phys &
                                   + (log10(fc(:)*m(:,k)/1.5e-12_kind_phys))**2._kind_phys)**(-1._kind_phys)
      end if

    end do level_loop

  end subroutine chem_usrrxt_gas_run

  subroutine comp_exp( x, y, n )
    implicit none

    real(kind_phys), intent(out) :: x(:)
    real(kind_phys), intent(in)  :: y(:)
    integer,  intent(in)  :: n

    x(:n) = exp( y(:n) )

  end subroutine comp_exp

end module chem_usrrxt_gas
