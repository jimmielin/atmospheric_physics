! Surface area density and effective radius of the tropospheric aerosol
! for heterogeneous chemistry (CAM's SAD_TROP and REFF_TROP), over the
! levels below the chemical tropopause.
!
! A thin wrapper over aero_state%surf_area_dens, the same method CAM's
! aero_model_surfarea calls, so gas-phase chemistry sees the surface area
! without aerosol-model internals (mode tables, species index maps)
! crossing the interface. Per mode, the mass fraction of the
! namelist-selected species types weights the surface and volume moments
! of the wet number distribution; the primary carbon mode is skipped.
! Everything bit-for-bit sensitive (the literal gas constant 287.04,
! real-valued exponents, the moment order) lives in the host's
! aerosol_state implementation, which is source-identical to CAM's.
! The per-mode surface area and wet diameter feed the aerosol-uptake user
! rates (usr_*_aer, CAM hetrxtrate). The stratospheric counterpart is
! aerosol_strat_surface_area.
!
! Order in the SDF: after mam_mode_metadata and tropopause_find, with the
! wet number mode diameter current, before the user rate scheme (CAM's
! position).
module aerosol_surface_area

  use ccpp_kinds,             only: kind_phys
  use aerosol_properties_mod, only: aerosol_properties
  use aerosol_state_mod,      only: aerosol_state

  implicit none
  private

  public :: aerosol_surface_area_init
  public :: aerosol_surface_area_run

  ! The active aerosol model instance, resolved at init.
  class(aerosol_properties), pointer :: aero_props => null()
  class(aerosol_state),      pointer :: aero_state => null()

  ! Species types counted toward the surface area (namelist).
  character(len=32), allocatable :: chem_types(:)

contains

!> \section arg_table_aerosol_surface_area_init Argument Table
!! \htmlinclude aerosol_surface_area_init.html
  subroutine aerosol_surface_area_init( amIRoot, iulog, sad_chem_spec_types, errmsg, errflg )
    use aerosol_model_instance, only: get_aerosol_model_instance

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(in)  :: sad_chem_spec_types(:)   ! species types that count toward the SAD
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: n

    call get_aerosol_model_instance( 'aerosol_surface_area', aero_props, aero_state, errmsg, errflg )
    if( errflg /= 0 ) return

    allocate( chem_types(size(sad_chem_spec_types)), stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) return
    chem_types(:) = sad_chem_spec_types(:)

    if( amIRoot ) then
       write(iulog,*) 'aerosol_surface_area: species types counted in the chemistry '// &
            'surface area density:'
       do n = 1, size( chem_types )
          if( len_trim( chem_types(n) ) > 0 ) write(iulog,*) '   '//trim( chem_types(n) )
       end do
    end if

  end subroutine aerosol_surface_area_init

!> \section arg_table_aerosol_surface_area_run Argument Table
!! \htmlinclude aerosol_surface_area_run.html
  subroutine aerosol_surface_area_run( ncol, pver, pi, pmid, temperature, troplev_chem, &
                                       sad_trop, reff_trop, sfc, dm_aer, errmsg, errflg )
    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: pi
    real(kind_phys),  intent(in)  :: pmid(:,:)             ! air pressure [Pa]
    real(kind_phys),  intent(in)  :: temperature(:,:)      ! [K]
    integer,          intent(in)  :: troplev_chem(:)       ! chemical tropopause level index
    real(kind_phys),  intent(out) :: sad_trop(:,:)         ! total surface area density [cm2 cm-3]
    real(kind_phys),  intent(out) :: reff_trop(:,:)        ! effective radius [cm]
    real(kind_phys),  intent(out) :: sfc(:,:,:)            ! per-mode surface area density [cm2 cm-3]
    real(kind_phys),  intent(out) :: dm_aer(:,:,:)         ! per-mode wet diameter [cm]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: beglev(ncol), endlev(ncol)
    real(kind_phys) :: relhum(ncol, pver)

    errmsg = ''
    errflg = 0

    ! CAM aero_model_surfarea: beglev = ltrop + 1, endlev = pver
    beglev(:) = troplev_chem(:ncol) + 1
    endlev(:) = pver

    ! The modal surf_area_dens does not read relative humidity (only the
    ! bulk implementation grows the dry radius with it), so none is plumbed
    ! until a non-modal aerosol state uses this scheme.
    relhum(:,:) = 0._kind_phys

    call aero_state%surf_area_dens( aero_props, chem_types, ncol, pver, &
                                    beglev, endlev, relhum, pmid, temperature, pi, &
                                    sad_trop, reff_trop, sfc=sfc, dm_aer=dm_aer )

  end subroutine aerosol_surface_area_run

end module aerosol_surface_area
