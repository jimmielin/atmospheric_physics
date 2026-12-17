module chem_photolysis_tuvx_jno
!---------------------------------------------------------------------
! NO photolysis in the Schumann-Runge bands (Minschwaner and Siskind,
! JGR, 1993) for the active chemistry mechanism when TUV-x provides the
! other photolysis rates. TUV-x does not compute this rate, so it is
! claimed from chem_photolysis_tuvx_map and filled after it.
!
! The calculation and its inputs are those of the lookup-table provider
! (mo_photo / mo_jshort): the same column geometry, the same layer above
! the model top, and the same solar flux rebinned onto the four bands.
! With the same model state both providers therefore give the same j(NO).
!
! List after chem_photolysis_tuvx_map and solar_irradiance_data.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys
  use mo_jshort,  only: nw_ms93

  implicit none
  private

  public :: chem_photolysis_tuvx_jno_init
  public :: chem_photolysis_tuvx_jno_timestep_init
  public :: chem_photolysis_tuvx_jno_run

  ! Model tops below this pressure need no layer above the top (the
  ! lookup-table provider's threshold).
  real(kind_phys), parameter :: ptop_no_layer_above = 10._kind_phys   ! [Pa]

  logical :: active = .false.
  integer :: jno_slot = 0           ! rate-array slot of the jno reaction
  logical :: layer_above = .false.  ! add a layer above the model top

  integer :: n2_ndx = 0, o2_ndx = 0, o3_ndx = 0, no_ndx = 0
  logical :: n2_is_inv = .false., o2_is_inv = .false., o3_is_inv = .false., no_is_inv = .false.

  real(kind_phys) :: r2d = 0._kind_phys         ! radians to degrees
  real(kind_phys) :: etf_ms93(nw_ms93) = 0._kind_phys   ! solar flux on the four bands [photons cm-2 s-1 nm-1]

contains

!> \section arg_table_chem_photolysis_tuvx_jno_init Argument Table
!! \htmlinclude chem_photolysis_tuvx_jno_init.html
  subroutine chem_photolysis_tuvx_jno_init( amIRoot, iulog, pver, pi, rearth, ptop_ref, &
       nbins_solar, wavelength_endpoints, errmsg, errflg )
    use chem_mechanism_mod,       only: mech, chem_mechanism_is_active
    use chem_photolysis_tuvx_map, only: chem_photolysis_tuvx_map_claim
    use mo_jshort,                only: jshort_jno_init

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: pi
    real(kind_phys),  intent(in)  :: rearth                   ! radius of the earth [m]
    real(kind_phys),  intent(in)  :: ptop_ref                 ! reference model top pressure [Pa]
    integer,          intent(in)  :: nbins_solar              ! solar spectrum bins
    real(kind_phys),  intent(in)  :: wavelength_endpoints(:)  ! spectrum bin edges [nm]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=*), parameter :: subname = 'chem_photolysis_tuvx_jno_init: '

    errmsg = ''
    errflg = 0
    active = .false.

    if( .not. chem_mechanism_is_active() ) return

    call chem_photolysis_tuvx_map_claim( 'jno', jno_slot, errmsg, errflg )
    if( errflg /= 0 ) return
    if( jno_slot < 1 ) return

    call find_absorber( 'N2', .true.,  n2_ndx, n2_is_inv )
    call find_absorber( 'O2', .true.,  o2_ndx, o2_is_inv )
    call find_absorber( 'O3', .false., o3_ndx, o3_is_inv )
    call find_absorber( 'NO', .false., no_ndx, no_is_inv )
    if( n2_ndx < 1 .or. o2_ndx < 1 .or. o3_ndx < 1 .or. no_ndx < 1 ) then
       errflg = 1
       errmsg = subname // 'mechanism ' // trim( mech%name ) // &
            ' has a jno reaction but not all of N2, O2, O3 and NO'
       return
    end if

    call jshort_jno_init( pver, pi, rearth )
    r2d = 180._kind_phys / pi
    layer_above = ptop_ref > ptop_no_layer_above

    call rebin_solar_flux( nbins_solar, wavelength_endpoints, errmsg, errflg )
    if( errflg /= 0 ) return

    active = .true.
    if( amIRoot ) then
       write(iulog,'(a)') subname // 'computing jno outside TUV-x (Minschwaner and Siskind 1993)'
    end if

  contains

    ! A name can be both a solution species and an invariant; the
    ! preference per absorber is that of the lookup-table provider.
    subroutine find_absorber( name, prefer_invariant, ndx, is_inv )
      character(len=*), intent(in)  :: name
      logical,          intent(in)  :: prefer_invariant
      integer,          intent(out) :: ndx
      logical,          intent(out) :: is_inv

      if( prefer_invariant ) then
         ndx    = mech%inv_ndx( name )
         is_inv = ndx > 0
         if( .not. is_inv ) ndx = mech%spc_ndx( name )
      else
         ndx    = mech%spc_ndx( name )
         is_inv = ndx < 1
         if( is_inv ) ndx = mech%inv_ndx( name )
      end if
    end subroutine find_absorber

  end subroutine chem_photolysis_tuvx_jno_init

!> \section arg_table_chem_photolysis_tuvx_jno_timestep_init Argument Table
!! \htmlinclude chem_photolysis_tuvx_jno_timestep_init.html
  subroutine chem_photolysis_tuvx_jno_timestep_init( nbins_solar, wavelength_endpoints, errmsg, errflg )

    integer,          intent(in)  :: nbins_solar              ! solar spectrum bins
    real(kind_phys),  intent(in)  :: wavelength_endpoints(:)  ! spectrum bin edges [nm]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    call rebin_solar_flux( nbins_solar, wavelength_endpoints, errmsg, errflg )

  end subroutine chem_photolysis_tuvx_jno_timestep_init

!> \section arg_table_chem_photolysis_tuvx_jno_run Argument Table
!! \htmlinclude chem_photolysis_tuvx_jno_run.html
  subroutine chem_photolysis_tuvx_jno_run( ncol, pver, zm, zi, phis, rga, zen_angle, max_zen_angle, &
       invariants, vmr, rate, errmsg, errflg )
    use chem_mechanism_mod, only: mech
    use mo_jshort,          only: sphers, slant_col, calc_jno

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: zm(:,:)            ! height above the surface at midpoints [m]
    real(kind_phys),  intent(in)    :: zi(:,:)            ! height above the surface at interfaces [m]
    real(kind_phys),  intent(in)    :: phis(:)            ! surface geopotential [m2 s-2]
    real(kind_phys),  intent(in)    :: rga                ! reciprocal of gravity [s2 m-1]
    real(kind_phys),  intent(in)    :: zen_angle(:)       ! solar zenith angle [rad]
    real(kind_phys),  intent(in)    :: max_zen_angle      ! zenith angle cutoff of the TUV-x rates [degrees]
    real(kind_phys),  intent(in)    :: invariants(:,:,:)  ! [molecules cm-3]
    real(kind_phys),  intent(in)    :: vmr(:,:,:)         ! mechanism order [mol mol-1]
    real(kind_phys),  intent(inout) :: rate(:,:,:)        ! fills the jno slot [s-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    real(kind_phys), parameter :: m2km  = 1.e-3_kind_phys
    real(kind_phys), parameter :: km2cm = 1.e5_kind_phys

    ! Work levels run from the top down; level 1 is the layer above the
    ! model top when there is one. calc_jno returns j(NO) from the bottom up.
    integer         :: nlev, p1, i
    real(kind_phys) :: sza, zsurf, inv_dz_top
    real(kind_phys) :: zkm(pver+1)                        ! level altitude above sea level [km]
    real(kind_phys) :: n2_den(pver+1), o2_den(pver+1), o3_den(pver+1), no_den(pver+1)   ! [molecules cm-3]
    real(kind_phys) :: o2_scol(pver+1), o3_scol(pver+1), no_scol(pver+1)                ! slant columns [molecules cm-2]
    real(kind_phys) :: delz(pver+1)                       ! layer thickness [cm]
    real(kind_phys) :: dsdh(0:pver+1,pver+1)              ! slant path through each layer crossed
    integer         :: nid(0:pver+1)                      ! layers crossed by the direct beam
    real(kind_phys) :: jno(pver+1)

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    if( layer_above ) then
       nlev = pver + 1
       p1   = 2
    else
       nlev = pver
       p1   = 1
    end if

    ! chem_photolysis_tuvx_map zeroed the slot; dark columns keep that zero.
    do i = 1, ncol
       sza = zen_angle(i) * r2d
       if( sza < 0._kind_phys .or. sza > max_zen_angle ) cycle

       zsurf = rga * phis(i)
       zkm(p1:nlev) = m2km * ( zm(i,:pver) + zsurf )

       call absorber_density( n2_ndx, n2_is_inv, n2_den(p1:nlev) )
       call absorber_density( o2_ndx, o2_is_inv, o2_den(p1:nlev) )
       call absorber_density( o3_ndx, o3_is_inv, o3_den(p1:nlev) )
       call absorber_density( no_ndx, no_is_inv, no_den(p1:nlev) )

       if( layer_above ) then
          ! O2 and O3 above the top fall off with a 7 km scale height.
          inv_dz_top = 1._kind_phys / ( m2km * ( zi(i,1) - zi(i,2) ) )
          o3_den(1) = o3_den(2) * 7.0_kind_phys * inv_dz_top
          o2_den(1) = o2_den(2) * 7.0_kind_phys * inv_dz_top
          no_den(1) = no_den(2) * 0.9_kind_phys
          n2_den(1) = n2_den(2) * 0.9_kind_phys
          zkm(1)    = zkm(2) + m2km * ( zi(i,1) - zi(i,2) )
       end if

       call sphers( nlev, zkm(:nlev), sza, dsdh(0:nlev,:nlev), nid(0:nlev) )
       delz(1:nlev-1) = km2cm * ( zkm(1:nlev-1) - zkm(2:nlev) )
       delz(nlev)     = 0._kind_phys
       call slant_col( nlev, delz(:nlev), dsdh(0:nlev,:nlev), nid(0:nlev), o2_den(:nlev), o2_scol(:nlev) )
       call slant_col( nlev, delz(:nlev), dsdh(0:nlev,:nlev), nid(0:nlev), o3_den(:nlev), o3_scol(:nlev) )
       call slant_col( nlev, delz(:nlev), dsdh(0:nlev,:nlev), nid(0:nlev), no_den(:nlev), no_scol(:nlev) )

       call calc_jno( nlev, etf_ms93, n2_den(:nlev), o2_scol(:nlev), o3_scol(:nlev), &
            no_scol(:nlev), jno(:nlev) )

       rate(i,pver:1:-1,jno_slot) = jno(1:pver)
    end do

  contains

    subroutine absorber_density( ndx, is_inv, den )
      integer,         intent(in)  :: ndx
      logical,         intent(in)  :: is_inv
      real(kind_phys), intent(out) :: den(:)

      if( is_inv ) then
         den(:) = invariants(i,:pver,ndx)
      else
         den(:) = vmr(i,:pver,ndx) * invariants(i,:pver,mech%indexm)
      end if
    end subroutine absorber_density

  end subroutine chem_photolysis_tuvx_jno_run

  ! Rebin the current solar spectrum onto the four Minschwaner-Siskind bands.
  subroutine rebin_solar_flux( nbins_solar, wavelength_endpoints, errmsg, errflg )
    use mo_jshort,             only: we_ms
    use mo_util,               only: rebin
    use solar_irradiance_data, only: sol_etf

    integer,          intent(in)  :: nbins_solar
    real(kind_phys),  intent(in)  :: wavelength_endpoints(:)   ! [nm]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( nbins_solar < 2 .or. .not. allocated( sol_etf ) ) then
       errflg = 1
       errmsg = 'chem_photolysis_tuvx_jno: no solar spectrum available; ' // &
            'list solar_irradiance_data before this scheme in the suite'
       return
    end if

    call rebin( nbins_solar, nw_ms93, wavelength_endpoints, we_ms, sol_etf, etf_ms93 )

  end subroutine rebin_solar_flux

end module chem_photolysis_tuvx_jno
