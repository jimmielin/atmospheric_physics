! Surface area density and effective radius of the stratospheric sulfate
! aerosol for the polar stratospheric cloud partition (CAM's REFF_STRAT),
! from the aerosol model top down to the chemical tropopause; the
! tropospheric levels stay zero.
!
! A thin wrapper over aero_state%surf_area_dens, the same method CAM's
! aero_model_strat_surfarea calls (the prognostic MAM stratospheric
! sulfate path), over the species types of sad_strat_spec_types. Without
! modal_strat_sulfate both outputs are zero, as CAM's.
! chem_strat_aerosol_sad takes this surface area when no prescribed
! VOLC_SAD constituent is in the suite, as CAM's driver does. The
! tropospheric counterpart is aerosol_surface_area; the bit-for-bit
! sensitive arithmetic lives in the host's aerosol_state implementation,
! source-identical to CAM's.
!
! Order in the SDF: after mam_mode_metadata, tropopause_find and
! chem_setinv, before chem_strat_aerosol_sad (CAM's position).
module aerosol_strat_surface_area

  use ccpp_kinds,             only: kind_phys
  use aerosol_properties_mod, only: aerosol_properties
  use aerosol_state_mod,      only: aerosol_state

  implicit none
  private

  public :: aerosol_strat_surface_area_init
  public :: aerosol_strat_surface_area_run

  ! The active aerosol model instance, resolved at init.
  class(aerosol_properties), pointer :: aero_props => null()
  class(aerosol_state),      pointer :: aero_state => null()

  ! Species types counted toward the surface area (namelist).
  character(len=32), allocatable :: strat_types(:)

  ! modal_strat_sulfate: the stratospheric surface area is zero without it.
  logical :: active = .false.

contains

!> \section arg_table_aerosol_strat_surface_area_init Argument Table
!! \htmlinclude aerosol_strat_surface_area_init.html
  subroutine aerosol_strat_surface_area_init( amIRoot, iulog, modal_strat_sulfate, &
                                              sad_strat_spec_types, errmsg, errflg )
    use aerosol_model_instance, only: get_aerosol_model_instance

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    logical,          intent(in)  :: modal_strat_sulfate       ! prognostic stratospheric sulfate on
    character(len=*), intent(in)  :: sad_strat_spec_types(:)   ! species types that count toward the SAD
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: n

    errmsg = ''
    errflg = 0

    ! CAM aero_model_strat_surfarea returns zeros unless modal_strat_sulfate
    active = modal_strat_sulfate
    if( .not. active ) then
       if( amIRoot ) write(iulog,*) 'aerosol_strat_surface_area_init: modal_strat_sulfate is off; '// &
            'the stratospheric modal surface area is zero'
       return
    end if

    call get_aerosol_model_instance( 'aerosol_strat_surface_area', aero_props, aero_state, errmsg, errflg )
    if( errflg /= 0 ) return

    allocate( strat_types(size(sad_strat_spec_types)), stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) return
    strat_types(:) = sad_strat_spec_types(:)

    if( amIRoot ) then
       write(iulog,*) 'aerosol_strat_surface_area: species types counted in the stratospheric '// &
            'surface area density:'
       do n = 1, size( strat_types )
          if( len_trim( strat_types(n) ) > 0 ) write(iulog,*) '   '//trim( strat_types(n) )
       end do
    end if

  end subroutine aerosol_strat_surface_area_init

!> \section arg_table_aerosol_strat_surface_area_run Argument Table
!! \htmlinclude aerosol_strat_surface_area_run.html
  subroutine aerosol_strat_surface_area_run( ncol, pver, pi, pmid, temperature, top_lev, &
                                             troplev_chem, strato_sad, reff_strat, errmsg, errflg )
    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: pi
    real(kind_phys),  intent(in)  :: pmid(:,:)             ! air pressure [Pa]
    real(kind_phys),  intent(in)  :: temperature(:,:)      ! [K]
    integer,          intent(in)  :: top_lev               ! top level of the aerosol model
    integer,          intent(in)  :: troplev_chem(:)       ! chemical tropopause level index
    real(kind_phys),  intent(out) :: strato_sad(:,:)       ! stratospheric surface area density [cm2 cm-3]
    real(kind_phys),  intent(out) :: reff_strat(:,:)       ! stratospheric effective radius [cm]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: beglev(ncol), endlev(ncol)
    real(kind_phys) :: relhum(ncol, pver)

    errmsg = ''
    errflg = 0

    strato_sad(:,:) = 0._kind_phys
    reff_strat(:,:) = 0._kind_phys

    if( .not. active ) return

    ! CAM aero_model_strat_surfarea: beglev = top_lev, endlev = ltrop (the chemical tropopause)
    beglev(:) = top_lev
    endlev(:) = troplev_chem(:ncol)

    ! See aerosol_surface_area_run on the unused relative humidity.
    relhum(:,:) = 0._kind_phys

    call aero_state%surf_area_dens( aero_props, strat_types, ncol, pver, &
                                    beglev, endlev, relhum, pmid, temperature, pi, &
                                    strato_sad, reff_strat )

  end subroutine aerosol_strat_surface_area_run

end module aerosol_strat_surface_area
