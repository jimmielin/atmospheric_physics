! Lightning flash rates and the resulting NO production.
!
! Science: flash frequency from convective cloud top height over land and
! ocean (Price, Penner, Prather 1997), cloud-to-ground fraction from the
! discharge-zone depth (Price and Rind 1993), NO production proportional
! to discharge energy and distributed vertically up to the cloud top
! (Pickering et al. 1998).
!
! This module is the portable science core of CAM's mo_lightning, shared
! verbatim between the hosts:
! - CAM calls lightning_nox_core_init / lightning_flash_rates /
!   lightning_global_totals / lightning_no_vertical_dist from its
!   per-chunk wrapper (src/chemistry/mozart/mo_lightning.F90).
! - CAM-SIMA runs the CCPP phases lightning_nox_init / lightning_nox_run,
!   which orchestrate the same three steps over the task's columns.
! The global flash-frequency and NO-production totals use shr_reprosum
! (host-provided), so the sums are bit-for-bit independent of the
! physics decomposition and of the inactive (zero) columns CAM includes.
!
! The NO production rate feeds the external forcing of the chemistry
! (CAM mo_setext; CAM-SIMA chem_extfrc). The cloud-to-ground flash
! frequency is exported to the surface coupler for the land model: CAM
! stores it in the LGHT_FLASH_FREQ physics buffer field that camsrfexch
! copies out; CAM-SIMA binds the run-phase output directly to the
! coupler export variable (Sa_lightning, advertised when drv_flds_in
! sets atm_provides_lightning).
module lightning_nox

  use ccpp_kinds, only: kind_phys

  implicit none
  private
  save

  ! CCPP entry points (CAM-SIMA)
  public :: lightning_nox_init
  public :: lightning_nox_run

  ! portable core, called per chunk by CAM's mo_lightning wrapper
  public :: lightning_nox_core_init
  public :: lightning_flash_rates
  public :: lightning_global_totals
  public :: lightning_no_vertical_dist

  ! NO production is active (lght_no_prd_factor > 0); flash-rate
  ! diagnostics are computed either way
  logical, public, protected :: calc_nox_prod = .false.

  ! configuration resolved by lightning_nox_core_init
  real(kind_phys) :: factor     = 0.1_kind_phys       ! NO production scaling, 0.1 * lght_no_prd_factor [1]
  real(kind_phys) :: geo_factor = -huge(1._kind_phys) ! grid cell area factor, ngcols/(4 pi) [1]
  real(kind_phys) :: rearth     = -huge(1._kind_phys) ! radius of earth [m]
  real(kind_phys) :: lat25      = -huge(1._kind_phys) ! 25 degrees latitude [rad]
  real(kind_phys) :: vdist(16,3)                      ! vertical distribution of lightning NO [percent per km]

  real(kind_phys), parameter :: secpyr = 365._kind_phys * 8.64e4_kind_phys ! seconds per year [s]
  real(kind_phys), parameter :: land   = 1._kind_phys
  real(kind_phys), parameter :: t0     = 273._kind_phys ! discharge-zone temperature threshold [K]
  real(kind_phys), parameter :: m2km   = 1.e-3_kind_phys
  real(kind_phys), parameter :: km2cm  = 1.e5_kind_phys

  ! cg/ic ratio polynomial coefficients [Price and Rind, 1993]
  real(kind_phys), parameter :: ca = .021_kind_phys
  real(kind_phys), parameter :: cb = -.648_kind_phys
  real(kind_phys), parameter :: cc = 7.49_kind_phys
  real(kind_phys), parameter :: cd = -36.54_kind_phys
  real(kind_phys), parameter :: ce = 64.09_kind_phys

contains

  ! Resolve the shared configuration. Both hosts call this once at
  ! initialization (CAM-SIMA through lightning_nox_init).
  subroutine lightning_nox_core_init(amIRoot, iulog, lght_no_prd_factor, &
       num_global_cols, pi, rearth_in, errmsg, errflg)

    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    real(kind_phys),    intent(in)  :: lght_no_prd_factor ! NO production scaling factor from namelist [1]
    integer,            intent(in)  :: num_global_cols    ! global physics column count [count]
    real(kind_phys),    intent(in)  :: pi                 ! pi constant [1]
    real(kind_phys),    intent(in)  :: rearth_in          ! radius of earth [m]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! user-controlled scaling factor to achieve arbitrary NO production,
    ! applied to the base factor as CAM's lightning_readnl does
    factor = 0.1_kind_phys
    if( lght_no_prd_factor /= 1._kind_phys ) then
       factor = factor*lght_no_prd_factor
    end if
    calc_nox_prod = lght_no_prd_factor > 0._kind_phys

    geo_factor = num_global_cols/(4._kind_phys*pi)
    rearth     = rearth_in
    lat25      = 25._kind_phys*(pi/180._kind_phys)

    !----------------------------------------------------------------------
    !       ... vdist(kk,itype) = % of lightning nox between (kk-1) and (kk)
    !           km for profile itype
    !----------------------------------------------------------------------
    vdist(:,1) = (/  3.0_kind_phys, 3.0_kind_phys, 3.0_kind_phys, 3.0_kind_phys, &   ! midlat cont
         3.4_kind_phys, 3.5_kind_phys, 3.6_kind_phys, 4.0_kind_phys, &
         5.0_kind_phys, 7.0_kind_phys, 9.0_kind_phys, 14.0_kind_phys, &
         16.0_kind_phys, 14.0_kind_phys, 8.0_kind_phys, 0.5_kind_phys /)
    vdist(:,2) = (/  2.5_kind_phys, 2.5_kind_phys, 2.5_kind_phys, 2.5_kind_phys, &   ! trop marine
         2.5_kind_phys, 2.5_kind_phys, 2.5_kind_phys, 6.1_kind_phys, &
         17.0_kind_phys, 15.4_kind_phys, 14.5_kind_phys, 13.0_kind_phys, &
         12.5_kind_phys, 2.8_kind_phys, 0.9_kind_phys, 0.3_kind_phys /)
    vdist(:,3) = (/  2.0_kind_phys, 2.0_kind_phys, 2.0_kind_phys, 1.5_kind_phys, &   ! trop cont
         1.5_kind_phys, 1.5_kind_phys, 3.0_kind_phys, 5.8_kind_phys, &
         7.6_kind_phys, 9.6_kind_phys, 11.0_kind_phys, 14.0_kind_phys, &
         14.0_kind_phys, 14.0_kind_phys, 8.2_kind_phys, 2.3_kind_phys /)

    if( amIRoot .and. calc_nox_prod ) then
       write(iulog,*) 'lightning_nox_core_init: lightning no production scaling factor = ',factor
    end if

  end subroutine lightning_nox_core_init

  ! Per-column flash frequencies, discharge diagnostics and column NO
  ! production (the first chunk loop of CAM's lightning_no_prod).
  ! Output arrays are zeroed over their full extent; the NO production
  ! outputs stay zero unless calc_nox_prod.
  subroutine lightning_flash_rates(ncol, pver, tfld, zmid_abs, zint_abs, &
       cldtop, cldbot, landfrac, ocnfrac, wght, &
       flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
       flash_energy, prod_no_col, glob_prod_no_col)

    integer,            intent(in)  :: ncol
    integer,            intent(in)  :: pver
    real(kind_phys),    intent(in)  :: tfld(:,:)               ! air temperature [K]
    real(kind_phys),    intent(in)  :: zmid_abs(:,:)           ! geopotential height above sea level [m] (layer centers)
    real(kind_phys),    intent(in)  :: zint_abs(:,:)           ! geopotential height above sea level [m] (interfaces)
    real(kind_phys),    intent(in)  :: cldtop(:)               ! vertical index of cloud top [index]
    real(kind_phys),    intent(in)  :: cldbot(:)               ! vertical index of cloud base [index]
    real(kind_phys),    intent(in)  :: landfrac(:)             ! land area fraction [fraction]
    real(kind_phys),    intent(in)  :: ocnfrac(:)              ! ocean area fraction [fraction]
    real(kind_phys),    intent(in)  :: wght(:)                 ! column integration weight [1]
    real(kind_phys),    intent(out) :: flash_freq(:)           ! lightning flash frequency [min-1]
    real(kind_phys),    intent(out) :: cld2grnd_flash_freq(:)  ! cloud-to-ground flash frequency [min-1]
    real(kind_phys),    intent(out) :: cldhgt(:)               ! convective cloud top height [km]
    real(kind_phys),    intent(out) :: dchgzone(:)             ! depth of discharge zone [km]
    real(kind_phys),    intent(out) :: cgic(:)                 ! cloud-to-ground / intracloud discharge ratio [1]
    real(kind_phys),    intent(out) :: flash_energy(:)         ! energy of flashes per second [J s-1]
    real(kind_phys),    intent(out) :: prod_no_col(:)          ! column NO production [N atoms cm-2 s-1]
    real(kind_phys),    intent(out) :: glob_prod_no_col(:)     ! column contribution to the global NO production [Tg N yr-1]

    integer         :: icol
    integer         :: cldtind    ! level index for cloud top
    integer         :: cldbind    ! level index for cloud base > 273k
    real(kind_phys) :: dchgz
    real(kind_phys) :: flash_freq_land, flash_freq_ocn

    flash_freq(:)          = 0._kind_phys
    cld2grnd_flash_freq(:) = 0._kind_phys
    cldhgt(:)              = 0._kind_phys
    dchgzone(:)            = 0._kind_phys
    cgic(:)                = 0._kind_phys
    flash_energy(:)        = 0._kind_phys
    prod_no_col(:)         = 0._kind_phys
    glob_prod_no_col(:)    = 0._kind_phys

    !--------------------------------------------------------------------------------
    !	... estimate flash frequency and resulting no emissions
    !           [price, penner, prather, 1997 (jgr)]
    !    lightning only occurs in convective clouds with a discharge zone, i.e.
    !    an altitude range where liquid water, ice crystals, and graupel coexist.
    !    we test this by examining the temperature at the cloud base.
    !    it is assumed that only one thunderstorm occurs per grid box, and its
    !    flash frequency is determined by the maximum cloud top height (not the
    !    depth of the discharge zone). this is somewhat speculative but yields
    !    reasonable results.
    !
    !       the cg/ic ratio is determined by an empirical formula from price and
    !    rind [1993]. the average energy of a cg flash is estimated as 6.7e9 j,
    !    and the average energy of a ic flash is assumed to be 1/10 of that value.
    !       the no production rate is assumed proportional to the discharge energy
    !    with 1e17 n atoms per j. the total number of n atoms is then distributed
    !    over the complete column of grid boxes.
    !--------------------------------------------------------------------------------
    col_loop : do icol = 1,ncol
       !--------------------------------------------------------------------------------
       ! 	... find cloud top and bottom level above 273k
       !--------------------------------------------------------------------------------
       cldtind = nint( cldtop(icol) )
       cldbind = nint( cldbot(icol) )
       do
          if( cldbind <= cldtind .or. tfld(icol,cldbind) < t0 ) then
             exit
          end if
          cldbind = cldbind - 1
       end do
       cloud_layer : if( cldtind < pver .and. cldtind > 0 .and. cldtind < cldbind ) then
          !--------------------------------------------------------------------------------
          !       ... compute cloud top height and depth of charging zone
          !--------------------------------------------------------------------------------
          cldhgt(icol)   = m2km*max( 0._kind_phys,zint_abs(icol,cldtind) )
          dchgz = cldhgt(icol) - m2km*zmid_abs(icol,cldbind)
          dchgzone(icol) = dchgz
          !--------------------------------------------------------------------------------
          !       ... compute flash frequency for given cloud top height
          !           (flashes storm^-1 min^-1)
          !--------------------------------------------------------------------------------
          flash_freq_land = 3.44e-5_kind_phys * cldhgt(icol)**4.9_kind_phys
          flash_freq_ocn  = 6.40e-4_kind_phys * cldhgt(icol)**1.7_kind_phys
          flash_freq(icol) = landfrac(icol)*flash_freq_land + &
                             ocnfrac(icol) *flash_freq_ocn

          !--------------------------------------------------------------------------------
          !   cgic = proportion of cloud-to-ground flashes
          ! NOx from lightning 1. Global distribution based on lightning physics, C Price et al
          ! JOURNAL OF GEOPHYSICAL RESEARCH, VOL. 102, NO. D5, PAGES 5929-5941, MARCH 20, 1997
          ! (https://agupubs.onlinelibrary.wiley.com/doi/epdf/10.1029/96JD03504)
          ! eq 14
          !--------------------------------------------------------------------------------
          cgic(icol) = 1._kind_phys/((((ca*dchgz + cb)*dchgz + cc) *dchgz + cd)*dchgz + ce)
          if( dchgz < 5.5_kind_phys ) then
             cgic(icol) = 0._kind_phys
          else if( dchgz > 14._kind_phys ) then
             cgic(icol) = .02_kind_phys
          end if

          cld2grnd_flash_freq(icol) = landfrac(icol)*flash_freq_land*cgic(icol) ! cld-to-grnd flash frq (per min)

          if (calc_nox_prod) then
             !--------------------------------------------------------------------------------
             !       ... compute flash energy (cg*6.7e9 + ic*6.7e8)
             !           and convert to total energy per second
             !           set ic = cg
             !--------------------------------------------------------------------------------
             flash_energy(icol) = 6.7e9_kind_phys * flash_freq(icol)/60._kind_phys
             !--------------------------------------------------------------------------------
             !       ... LKE Aug 23, 2005: scale production to account for different grid
             !           box sizes. This requires a reduction in the overall fudge factor
             !           (e.g., from 1.2 to 0.5)
             !--------------------------------------------------------------------------------
             flash_energy(icol) =  flash_energy(icol) * wght(icol) * geo_factor
             !--------------------------------------------------------------------------------
             ! 	... compute number of n atoms produced per second
             !           and convert to n atoms per second per cm2 and apply fudge factor
             !--------------------------------------------------------------------------------
             prod_no_col(icol) = 1.e17_kind_phys*flash_energy(icol)/(1.e4_kind_phys*rearth*rearth*wght(icol)) * factor

             !--------------------------------------------------------------------------------
             ! 	... compute global no production rate in tgn/yr:
             !           tgn per second: * 14.00674 * 1.65979e-24 * 1.e-12
             !             nb: 1.65979e-24 = 1/avo
             !           tgn per year: * secpyr
             !--------------------------------------------------------------------------------
             glob_prod_no_col(icol) = 1.e17_kind_phys*flash_energy(icol) &
                  * 14.00674_kind_phys * 1.65979e-24_kind_phys * 1.e-12_kind_phys * secpyr * factor
          end if
       end if cloud_layer
    end do col_loop

  end subroutine lightning_flash_rates

  ! Reproducible global totals of the flash frequency [s-1] and NO
  ! production [Tg N yr-1]. The value arrays hold every local column
  ! (CAM passes its chunked arrays including inactive zero columns,
  ! which contribute nothing to the fixed-point sums).
  subroutine lightning_global_totals(flash_freq_vals, glob_prod_no_col_vals, &
       nvals, mpicom, amIRoot, iulog, glob_flashfreq, glob_noprod)

    ! host-provided reproducible distributed sum
    use shr_reprosum_mod, only: shr_reprosum_calc

    integer,            intent(in)  :: nvals                        ! local column count [count]
    real(kind_phys),    intent(in)  :: flash_freq_vals(nvals)       ! lightning flash frequency [min-1]
    real(kind_phys),    intent(in)  :: glob_prod_no_col_vals(nvals) ! column contribution to the global NO production [Tg N yr-1]
    integer,            intent(in)  :: mpicom                       ! MPI communicator [index]
    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    real(kind_phys),    intent(out) :: glob_flashfreq               ! global flash frequency [s-1]
    real(kind_phys),    intent(out) :: glob_noprod                  ! global NO production rate [Tg N yr-1]

    real(kind_phys) :: wrk2(1)

    !--------------------------------------------------------------------------------
    ! 	... Accumulate global total, convert to flashes per second
    ! 	... Accumulate global NO production rate
    !--------------------------------------------------------------------------------
    call shr_reprosum_calc( flash_freq_vals, wrk2,nvals,nvals,1, commid=mpicom)
    glob_flashfreq=wrk2(1)/60._kind_phys
    call shr_reprosum_calc( glob_prod_no_col_vals, wrk2,nvals,nvals,1, commid=mpicom)
    glob_noprod = wrk2(1)
    if( amIRoot ) then
       write(iulog,*) ' '
       write(iulog,'(''Global flash freq (/s), lightning NOx (TgN/y) = '',2f10.4)') &
            glob_flashfreq, glob_noprod
    end if

  end subroutine lightning_global_totals

  ! Distribute the column NO production up to the cloud top
  ! [Pickering et al., 1998 (JGR)] (the second chunk loop of CAM's
  ! lightning_no_prod). prod_no is zeroed over its full extent and stays
  ! zero when the global production is not positive.
  subroutine lightning_no_vertical_dist(ncol, pver, glob_noprod, cldtop, &
       cldhgt, rlats, landfrac, prod_no_col, zint_abs, prod_no)

    integer,            intent(in)  :: ncol
    integer,            intent(in)  :: pver
    real(kind_phys),    intent(in)  :: glob_noprod       ! global NO production rate [Tg N yr-1]
    real(kind_phys),    intent(in)  :: cldtop(:)         ! vertical index of cloud top [index]
    real(kind_phys),    intent(in)  :: cldhgt(:)         ! convective cloud top height [km]
    real(kind_phys),    intent(in)  :: rlats(:)          ! column latitudes [rad]
    real(kind_phys),    intent(in)  :: landfrac(:)       ! land area fraction [fraction]
    real(kind_phys),    intent(in)  :: prod_no_col(:)    ! column NO production [N atoms cm-2 s-1]
    real(kind_phys),    intent(in)  :: zint_abs(:,:)     ! geopotential height above sea level [m] (interfaces)
    real(kind_phys),    intent(out) :: prod_no(:,:)      ! NO production rate [molecules cm-3 s-1]

    integer         :: icol, cldtind, itype, k, kk, zlow_ind, zhigh_ind
    real(kind_phys) :: frac_sum   ! work variable
    real(kind_phys) :: zlow, zhigh, zlow_scal, zhigh_scal, fraction
    real(kind_phys) :: wrk, wrk1

    prod_no(:,:) = 0._kind_phys

    if( .not. calc_nox_prod ) then
       return
    end if
    if( glob_noprod <= 0._kind_phys ) then
       return
    end if

    !--------------------------------------------------------------------------------
    !	... Distribute production up to cloud top [Pickering et al., 1998 (JGR)]
    !--------------------------------------------------------------------------------
    do icol = 1,ncol
       cldtind = nint( cldtop(icol) )
       if( prod_no_col(icol) > 0._kind_phys ) then
          if( cldhgt(icol) > 0._kind_phys ) then
             if( abs( rlats(icol) ) > lat25 ) then
                itype = 1                                                     ! midlatitude continental
             else if( nint( landfrac(icol) ) == nint( land ) ) then
                itype = 3                                                     ! tropical continental
             else
                itype = 2                                                     ! topical marine
             end if
             frac_sum = 0._kind_phys
             do k = cldtind,pver
                zlow       = zint_abs(icol,k+1) * m2km                        ! lower interface height (km)
                zlow_scal  = zlow * 16._kind_phys/cldhgt(icol)                ! scale to 16 km convection height
                zlow_ind   = max( 1,INT(zlow_scal)+1 )                        ! lowest vdist index to include in layer
                zhigh      = zint_abs(icol,k) * m2km                          ! upper interface height (km)
                zhigh_scal = zhigh * 16._kind_phys/cldhgt(icol)               ! height (km) scaled to 16km convection height
                zhigh_ind  = max( 1,MIN( 16,INT(zhigh_scal)+1 ) )             ! highest vdist index to include in layer
                do kk = zlow_ind,zhigh_ind
                   wrk  = kk
                   wrk1 = kk - 1
                   fraction = min( zhigh_scal,wrk ) &                         ! fraction of vdist in this model layer
                        - max( zlow_scal,wrk1 )
                   fraction = max( 0._kind_phys, min( 1._kind_phys,fraction ) )
                   frac_sum = frac_sum + fraction*vdist(kk,itype)
                   prod_no(icol,k) = prod_no(icol,k) &                        ! sum the fraction of column NOx in layer k
                        + fraction*vdist(kk,itype)*.01_kind_phys
                end do
                prod_no(icol,k) = prod_no_col(icol) * prod_no(icol,k) &       ! multiply fraction by column amount
                                  / (km2cm*(zhigh - zlow))                    ! and convert to atom N cm^-3 s^-1
             end do
          end if
       end if
    end do

  end subroutine lightning_no_vertical_dist

!> \section arg_table_lightning_nox_init Argument Table
!! \htmlinclude lightning_nox_init.html
  subroutine lightning_nox_init(amIRoot, iulog, lght_no_prd_factor, &
       num_global_cols, pi, rearth_in, errmsg, errflg)

    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    real(kind_phys),    intent(in)  :: lght_no_prd_factor ! NO production scaling factor from namelist [1]
    integer,            intent(in)  :: num_global_cols    ! global physics column count [count]
    real(kind_phys),    intent(in)  :: pi                 ! pi constant [1]
    real(kind_phys),    intent(in)  :: rearth_in          ! radius of earth [m]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    call lightning_nox_core_init(amIRoot, iulog, lght_no_prd_factor, &
         num_global_cols, pi, rearth_in, errmsg, errflg)

  end subroutine lightning_nox_init

!> \section arg_table_lightning_nox_run Argument Table
!! \htmlinclude lightning_nox_run.html
  subroutine lightning_nox_run(ncol, pver, mpicom, amIRoot, iulog, rga, &
       phis, zm, zi, t, cldtop, cldbot, landfrac, ocnfrac, lat, wght, &
       prod_no, flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
       flash_energy, glob_prod_no_col, errmsg, errflg)

    integer,            intent(in)  :: ncol
    integer,            intent(in)  :: pver
    integer,            intent(in)  :: mpicom                  ! MPI communicator [index]
    logical,            intent(in)  :: amIRoot
    integer,            intent(in)  :: iulog
    real(kind_phys),    intent(in)  :: rga                     ! reciprocal of gravitational acceleration [s2 m-1]
    real(kind_phys),    intent(in)  :: phis(:)                 ! surface geopotential [m2 s-2]
    real(kind_phys),    intent(in)  :: zm(:,:)                 ! geopotential height wrt surface [m] (layer centers)
    real(kind_phys),    intent(in)  :: zi(:,:)                 ! geopotential height wrt surface [m] (interfaces)
    real(kind_phys),    intent(in)  :: t(:,:)                  ! air temperature [K]
    integer,            intent(in)  :: cldtop(:)               ! vertical index of cloud top [index]
    integer,            intent(in)  :: cldbot(:)               ! vertical index of cloud base [index]
    real(kind_phys),    intent(in)  :: landfrac(:)             ! land area fraction [fraction]
    real(kind_phys),    intent(in)  :: ocnfrac(:)              ! ocean area fraction [fraction]
    real(kind_phys),    intent(in)  :: lat(:)                  ! column latitudes [rad]
    real(kind_phys),    intent(in)  :: wght(:)                 ! column integration weight [1]
    real(kind_phys),    intent(out) :: prod_no(:,:)            ! NO production rate [molecules cm-3 s-1]
    real(kind_phys),    intent(out) :: flash_freq(:)           ! lightning flash frequency [min-1]
    real(kind_phys),    intent(out) :: cld2grnd_flash_freq(:)  ! cloud-to-ground flash frequency [min-1]
    real(kind_phys),    intent(out) :: cldhgt(:)               ! convective cloud top height [km]
    real(kind_phys),    intent(out) :: dchgzone(:)             ! depth of discharge zone [km]
    real(kind_phys),    intent(out) :: cgic(:)                 ! cloud-to-ground / intracloud discharge ratio [1]
    real(kind_phys),    intent(out) :: flash_energy(:)         ! energy of flashes per second [J s-1]
    real(kind_phys),    intent(out) :: glob_prod_no_col(:)     ! column contribution to the global NO production [Tg N yr-1]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    real(kind_phys) :: zsurf(ncol)             ! surface geopotential height [m]
    real(kind_phys) :: zmid_abs(ncol, pver)    ! geopotential height above sea level [m] (layer centers)
    real(kind_phys) :: zint_abs(ncol, pver+1)  ! geopotential height above sea level [m] (interfaces)
    real(kind_phys) :: cldtop_r(ncol)          ! vertical index of cloud top [index]
    real(kind_phys) :: cldbot_r(ncol)          ! vertical index of cloud base [index]
    real(kind_phys) :: prod_no_col(ncol)       ! column NO production [N atoms cm-2 s-1]
    real(kind_phys) :: glob_flashfreq          ! global flash frequency [s-1]
    real(kind_phys) :: glob_noprod             ! global NO production rate [Tg N yr-1]
    integer         :: k

    errmsg = ''
    errflg = 0

    ! The core keeps CAM's real-valued cloud indices (pbuf CLDTOP/CLDBOT);
    ! the CCPP convection chain provides integers, which convert exactly.
    cldtop_r(:ncol) = real(cldtop(:ncol), kind_phys)
    cldbot_r(:ncol) = real(cldbot(:ncol), kind_phys)

    ! heights above sea level, as CAM's wrapper forms them from the state
    zsurf(:ncol) = phis(:ncol)*rga
    do k = 1,pver
       zmid_abs(:ncol,k) = zm(:ncol,k) + zsurf(:ncol)
       zint_abs(:ncol,k) = zi(:ncol,k) + zsurf(:ncol)
    end do
    zint_abs(:ncol,pver+1) = zi(:ncol,pver+1) + zsurf(:ncol)

    call lightning_flash_rates(ncol, pver, t, zmid_abs, zint_abs, &
         cldtop_r, cldbot_r, landfrac, ocnfrac, wght, &
         flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
         flash_energy, prod_no_col, glob_prod_no_col)

    if( .not. calc_nox_prod ) then
       prod_no(:,:) = 0._kind_phys
       return
    end if

    call lightning_global_totals(flash_freq(:ncol), glob_prod_no_col(:ncol), &
         ncol, mpicom, amIRoot, iulog, glob_flashfreq, glob_noprod)

    call lightning_no_vertical_dist(ncol, pver, glob_noprod, cldtop_r, &
         cldhgt, lat, landfrac, prod_no_col, zint_abs, prod_no)

  end subroutine lightning_nox_run

end module lightning_nox
