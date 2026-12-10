module chem_mechanism_select
!---------------------------------------------------------------------
! Owns the chem_mechanism namelist variable, activates the selected
! gas-phase chemistry mechanism via the host-generated factory
! submodule, registers its dynamic constituents, and exports its array
! dimensions to downstream chemistry schemes.
!
! When chem_mechanism is empty, registers no constituents and exports
! zero dimensions so downstream chemistry schemes idle cleanly.
!---------------------------------------------------------------------
  implicit none
  private

  public :: chem_mechanism_select_register
  public :: chem_mechanism_select_init
  public :: chem_mechanism_select_final

contains

!> \section arg_table_chem_mechanism_select_register Argument Table
!! \htmlinclude chem_mechanism_select_register.html
  subroutine chem_mechanism_select_register( chem_mechanism, constituent_props, &
                                             nspecies, nrxt, nphot, ninv, nextfrc, &
                                             nimplicit, errmsg, errflg )
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use chem_mechanism_mod,        only: mech, chem_mechanism_activate

    character(len=*),                     intent(in)  :: chem_mechanism
    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    integer,                              intent(out) :: nspecies   ! solution species
    integer,                              intent(out) :: nrxt       ! reactions, photolysis in slots 1:nphot
    integer,                              intent(out) :: nphot      ! photolysis reactions
    integer,                              intent(out) :: ninv       ! invariant species
    integer,                              intent(out) :: nextfrc    ! externally forced species
    integer,                              intent(out) :: nimplicit  ! implicit-class species
    character(len=*),                     intent(out) :: errmsg
    integer,                              intent(out) :: errflg

    errmsg = ''
    errflg = 0

    nspecies  = 0
    nrxt      = 0
    nphot     = 0
    ninv      = 0
    nextfrc   = 0
    nimplicit = 0

    if( len_trim( chem_mechanism ) == 0 ) then
       allocate( constituent_props(0), stat=errflg, errmsg=errmsg )
       return
    end if

    call chem_mechanism_activate( trim( chem_mechanism ), constituent_props, errmsg, errflg )
    if( errflg /= 0 ) return

    nspecies  = mech%nspecies
    nrxt      = mech%nrxt
    nphot     = mech%nphot
    ninv      = mech%ninv
    nextfrc   = mech%nextfrc
    nimplicit = mech%nimplicit

  end subroutine chem_mechanism_select_register

!> \section arg_table_chem_mechanism_select_init Argument Table
!! \htmlinclude chem_mechanism_select_init.html
  subroutine chem_mechanism_select_init( amIRoot, iulog, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    if( amIRoot ) then
       write(iulog,'(a)') 'chem_mechanism_select: active gas-phase mechanism ' // trim( mech%name )
       write(iulog,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') '  species ', mech%nspecies, &
            ', short-lived ', mech%nslvd, ', reactions ', mech%nrxt, &
            ', photolysis ', mech%nphot, ', invariants ', mech%ninv, ', ext forcing ', mech%nextfrc
       if( mech%is_vector ) then
          write(iulog,'(a,i0)') '  vector solver, block length ', mech%veclen
       else
          write(iulog,'(a)') '  scalar solver'
       end if
    end if

  end subroutine chem_mechanism_select_init

!> \section arg_table_chem_mechanism_select_final Argument Table
!! \htmlinclude chem_mechanism_select_final.html
  subroutine chem_mechanism_select_final( errmsg, errflg )
    use chem_mechanism_mod, only: chem_mechanism_solver_final, chem_mechanism_reset

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    call chem_mechanism_solver_final( errmsg, errflg )
    call chem_mechanism_reset()

  end subroutine chem_mechanism_select_final

end module chem_mechanism_select
