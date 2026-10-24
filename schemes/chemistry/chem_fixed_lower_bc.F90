module chem_fixed_lower_bc
!---------------------------------------------------------------------
! Fixed lower boundary mixing ratios of the long-lived species, CAM's
! flbc_set: after the solver and the aerosol cluster, the bottom-layer
! vmr of every mechanism species in flbc_list is overwritten with the
! lower boundary value of the step. The file, its time window and the
! horizontal and time interpolation belong to
! prescribe_lower_boundary_conditions, which must precede this scheme
! in the suite and never writes a constituent itself: this scheme
! activates the mechanism species there (lbc_activate_species) and
! reads their per-column values each step. Listed names that are not
! mechanism species are left for another consumer to activate (CAM
! uses them for the radiation greenhouse gases); a name no scheme
! activates is an error at the provider's first timestep. Idle without
! an active mechanism or without a lower boundary file.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_fixed_lower_bc_init
  public :: chem_fixed_lower_bc_run

  integer              :: nlbc = 0      ! activated mechanism species
  integer, allocatable :: lbc_ndx(:)    ! their activation handle for lbc_column_vmr
  integer, allocatable :: lbc_slot(:)   ! their slot in the working vmr (constituent index)

contains

!> \section arg_table_chem_fixed_lower_bc_init Argument Table
!! \htmlinclude arg_table_chem_fixed_lower_bc_init.html
  subroutine chem_fixed_lower_bc_init( amIRoot, iulog, errmsg, errflg )
    use chem_mechanism_mod, only: chem_mechanism_is_active, mech
    use chem_species_map,   only: chem_spc_cnst_ndx
    use prescribe_lower_boundary_conditions, only: lbc_initialized, lbc_species_count, &
                                                   lbc_species_name, lbc_activate_species

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer           :: m, n, spc, slot, handle
    character(len=16) :: name

    errmsg = ''
    errflg = 0
    nlbc = 0
    if( allocated( lbc_ndx ) ) deallocate( lbc_ndx )
    if( allocated( lbc_slot ) ) deallocate( lbc_slot )

    if( .not. chem_mechanism_is_active() ) return

    if( .not. lbc_initialized ) then
       errflg = 1
       errmsg = 'chem_fixed_lower_bc_init: prescribe_lower_boundary_conditions must precede ' // &
                'chem_fixed_lower_bc in the suite'
       return
    end if

    n = lbc_species_count()
    if( n == 0 ) return

    allocate( lbc_ndx(n), lbc_slot(n), stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = 'chem_fixed_lower_bc_init: failed to allocate the species lists: ' // trim( errmsg )
       return
    end if

    do m = 1, n
       name = lbc_species_name( m )
       spc = mech%spc_ndx( trim( name ) )
       ! not a mechanism species: prescribe_lower_boundary_conditions keeps it
       if( spc < 1 ) cycle
       ! the working vmr is in constituent order, so the species map gives the slot (CAM: map2chm)
       slot = chem_spc_cnst_ndx( spc )
       if( slot < 1 ) cycle
       call lbc_activate_species( trim( name ), handle )
       if( handle < 1 ) then
          errflg = 1
          errmsg = 'chem_fixed_lower_bc_init: could not activate listed species "' // trim( name ) // '"'
          return
       end if
       nlbc = nlbc + 1
       lbc_ndx(nlbc)  = handle
       lbc_slot(nlbc) = slot
    end do

    if( amIRoot ) then
       write(iulog,*) 'chem_fixed_lower_bc_init: mechanism species with fixed lower boundary values:'
       do m = 1, nlbc
          write(iulog,*) '  ', trim( lbc_species_name( lbc_ndx(m) ) )
       end do
    end if

  end subroutine chem_fixed_lower_bc_init

!> \section arg_table_chem_fixed_lower_bc_run Argument Table
!! \htmlinclude arg_table_chem_fixed_lower_bc_run.html
  subroutine chem_fixed_lower_bc_run( ncol, pver, vmr_ws, errmsg, errflg )
    use prescribe_lower_boundary_conditions, only: lbc_column_vmr

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(inout) :: vmr_ws(:,:,:)   ! workspace, constituent order [mol mol-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer         :: m
    real(kind_phys) :: lbc(ncol)

    errmsg = ''
    errflg = 0

    do m = 1, nlbc
       call lbc_column_vmr( lbc_ndx(m), ncol, lbc, errmsg, errflg )
       if( errflg /= 0 ) return
       vmr_ws(:ncol, pver, lbc_slot(m)) = lbc(:ncol)
    end do

  end subroutine chem_fixed_lower_bc_run

end module chem_fixed_lower_bc
