module chem_ghg_rates
!---------------------------------------------------------------------
! Prescribed greenhouse gas loss rates for the reduced ghg chemistry:
! the reaction-rate side of CAM's mo_ghg_chem.
!
! The N2O, CH4, CFC11 and CFC12 loss reactions take zonal monthly
! climatological loss frequencies from the bndtvg dataset, zeroed in
! the bottom two levels; the Lyman-alpha H2O loss takes the h2orates
! dataset in daylight columns (zenith angle below pi/2) and zero
! elsewhere. Runs after the user rate constants and before the
! invariant adjustment, where CAM sets these rates.
!
! Active only for a mechanism carrying the four loss reactions: CAM
! aborts when the reactions are missing, but here every mechanism
! package shares one executable and the chem_mechanism namelist
! selects one, so a mechanism without ghg chemistry idles this scheme
! (the chem_strat_het_rates idiom).
!---------------------------------------------------------------------
  use ccpp_kinds,              only: kind_phys
  use chem_zonal_boundarydata, only: zonal_boundarydata_t

  implicit none
  private

  public :: chem_ghg_rates_init
  public :: chem_ghg_rates_timestep_init
  public :: chem_ghg_rates_run
  public :: chem_ghg_rates_final

  ! state read by chem_ghg_rates_diagnostics
  public :: chem_ghg_rates_is_active
  public :: chem_ghg_rates_lyman_alpha_active

  logical :: active = .false.      ! the mechanism carries the four loss reactions
  logical :: lyman_alpha = .false. ! h2orates data read and lyman_alpha reaction tagged

  integer :: n2o_rxt = 0, ch4_rxt = 0, cfc11_rxt = 0, cfc12_rxt = 0
  integer :: lyman_alpha_rxt = 0

  real(kind_phys) :: half_pi = 0._kind_phys

  ! the greenhouse gas loss frequencies (TN2O, TCH4, TCFC11, TCFC12)
  ! and the Lyman-alpha H2O loss rate (jh2o)
  type(zonal_boundarydata_t) :: chemdata
  type(zonal_boundarydata_t) :: h2orate_data

contains

!> \section arg_table_chem_ghg_rates_init Argument Table
!! \htmlinclude chem_ghg_rates_init.html
  subroutine chem_ghg_rates_init( amIRoot, iulog, pi, ncol, lat, pref_mid, &
       bndtvg, h2orates, errmsg, errflg )
    use chem_mechanism_mod,      only: mech, chem_mechanism_is_active
    use chem_zonal_boundarydata, only: zonal_boundarydata_init

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    real(kind_phys),  intent(in)  :: pi          ! pi constant [1]
    integer,          intent(in)  :: ncol        ! number of columns [count]
    real(kind_phys),  intent(in)  :: lat(:)      ! latitude of columns [rad]
    real(kind_phys),  intent(in)  :: pref_mid(:) ! reference midpoint pressures [Pa]
    character(len=*), intent(in)  :: bndtvg      ! greenhouse gas loss rate dataset
    character(len=*), intent(in)  :: h2orates    ! Lyman-alpha H2O loss rate dataset ('UNSET' disables)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=6), parameter :: nc_names(4) = &
         (/ 'TN2O  ', 'TCH4  ', 'TCFC11', 'TCFC12' /)
    integer :: ids(4)
    character(len=*), parameter :: subname = 'chem_ghg_rates_init: '

    errmsg = ''
    errflg = 0
    active = .false.
    lyman_alpha = .false.

    if( .not. chem_mechanism_is_active() ) return

    n2o_rxt         = mech%rxt_ndx( 'n2o_loss' )
    ch4_rxt         = mech%rxt_ndx( 'ch4_loss' )
    cfc11_rxt       = mech%rxt_ndx( 'cfc11_loss' )
    cfc12_rxt       = mech%rxt_ndx( 'cfc12_loss' )
    lyman_alpha_rxt = mech%rxt_ndx( 'lyman_alpha' )

    ids = (/ n2o_rxt, ch4_rxt, cfc11_rxt, cfc12_rxt /)
    if( all( ids < 1 ) ) return
    if( any( ids < 1 ) ) then
      errmsg = subname // 'mechanism "' // trim( mech%name ) // &
               '" tags only part of the n2o/ch4/cfc11/cfc12 loss reactions'
      errflg = 1
      return
    end if
    active = .true.

    half_pi = pi/2._kind_phys

    if( len_trim( bndtvg ) == 0 .or. trim( bndtvg ) == 'UNSET' ) then
      errmsg = subname // 'bndtvg must point to the greenhouse gas loss rate ' // &
               'dataset when the mechanism carries the ghg loss reactions'
      errflg = 1
      return
    end if
    call zonal_boundarydata_init( chemdata, trim( bndtvg ), nc_names, ncol, lat, &
         pi, pref_mid, amIRoot, iulog, errmsg, errflg )
    if( errflg /= 0 ) return

    ! CAM activates the Lyman-alpha loss only when both the dataset and the
    ! reaction are present; without the dataset the rate stays zero.
    if( len_trim( h2orates ) > 0 .and. trim( h2orates ) /= 'UNSET' .and. &
        lyman_alpha_rxt > 0 ) then
      call zonal_boundarydata_init( h2orate_data, trim( h2orates ), (/ 'jh2o' /), &
           ncol, lat, pi, pref_mid, amIRoot, iulog, errmsg, errflg )
      if( errflg /= 0 ) return
      lyman_alpha = .true.
    end if

  end subroutine chem_ghg_rates_init

!> \section arg_table_chem_ghg_rates_timestep_init Argument Table
!! \htmlinclude chem_ghg_rates_timestep_init.html
  subroutine chem_ghg_rates_timestep_init( calday, errmsg, errflg )
    use chem_zonal_boundarydata, only: zonal_boundarydata_update

    real(kind_phys),  intent(in)  :: calday ! current fractional calendar day of year
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    call zonal_boundarydata_update( chemdata, calday, errmsg, errflg )
    if( errflg /= 0 ) return
    if( lyman_alpha ) then
      call zonal_boundarydata_update( h2orate_data, calday, errmsg, errflg )
      if( errflg /= 0 ) return
    end if

  end subroutine chem_ghg_rates_timestep_init

!> \section arg_table_chem_ghg_rates_run Argument Table
!! \htmlinclude chem_ghg_rates_run.html
  subroutine chem_ghg_rates_run( ncol, pver, zen_angle, rate, errmsg, errflg )

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: zen_angle(:) ! solar zenith angle [rad]
    real(kind_phys),  intent(inout) :: rate(:,:,:)  ! reaction rate constants
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: i, k

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    !-----------------------------------------------------------------------
    !        ... set the prescribed loss frequencies, zero in the bottom
    !            two levels.  Source: mo_ghg_chem ghg_chem_set_rates
    !-----------------------------------------------------------------------
    do k = 1,pver-2
      do i = 1,ncol
        rate(i,k,n2o_rxt)   = chemdata%datainst(i,k,1)
        rate(i,k,ch4_rxt)   = chemdata%datainst(i,k,2)
        rate(i,k,cfc11_rxt) = chemdata%datainst(i,k,3)
        rate(i,k,cfc12_rxt) = chemdata%datainst(i,k,4)
      end do
    end do

    rate(:ncol,pver-1:pver,n2o_rxt)   = 0._kind_phys
    rate(:ncol,pver-1:pver,ch4_rxt)   = 0._kind_phys
    rate(:ncol,pver-1:pver,cfc11_rxt) = 0._kind_phys
    rate(:ncol,pver-1:pver,cfc12_rxt) = 0._kind_phys

    if( lyman_alpha_rxt > 0 ) then
      rate(:ncol,:,lyman_alpha_rxt) = 0._kind_phys
    end if

    if( lyman_alpha ) then
      do i = 1,ncol
        if( zen_angle(i) < half_pi ) then
          rate(i,:,lyman_alpha_rxt) = h2orate_data%datainst(i,:,1)
        end if
      end do
    end if

  end subroutine chem_ghg_rates_run

!> \section arg_table_chem_ghg_rates_final Argument Table
!! \htmlinclude chem_ghg_rates_final.html
  subroutine chem_ghg_rates_final( errmsg, errflg )
    use chem_zonal_boundarydata, only: zonal_boundarydata_final

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call zonal_boundarydata_final( chemdata )
    call zonal_boundarydata_final( h2orate_data )
    active = .false.
    lyman_alpha = .false.

  end subroutine chem_ghg_rates_final

  ! State accessors for chem_ghg_rates_diagnostics:

  pure logical function chem_ghg_rates_is_active()
    chem_ghg_rates_is_active = active
  end function chem_ghg_rates_is_active

  pure logical function chem_ghg_rates_lyman_alpha_active()
    chem_ghg_rates_lyman_alpha_active = lyman_alpha
  end function chem_ghg_rates_lyman_alpha_active

end module chem_ghg_rates
