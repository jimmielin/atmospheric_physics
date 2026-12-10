module chem_ghg_lower_bc
!---------------------------------------------------------------------
! Bottom-two-level lower boundary pin for reduced GHG chemistry
! (N2O, CH4, CFC11, CFC12). Must run immediately after chem_fixed_lower_bc.
!
! For each gas: if listed in flbc_list, level pver is copied to level
! pver-1; otherwise both bottom levels are set to the global mean from
! prescribe_lower_boundary_conditions (using CFC11eq for CFC11). Active
! only when the mechanism defines the four *_loss GHG reactions.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_ghg_lower_bc_init
  public :: chem_ghg_lower_bc_run

  integer, parameter :: ngas = 4
  character(len=6), parameter :: gas_names(ngas) = &
       (/ 'N2O   ', 'CH4   ', 'CFC11 ', 'CFC12 ' /)

  logical :: active = .false.
  logical :: file_claimed(ngas) = .false. ! gas is in flbc_list: pin from the applied file value
  integer :: mean_handle(ngas)  = 0       ! provider handle for the global mean fill otherwise
  integer :: slot(ngas)         = 0       ! constituent slot in the working vmr

contains

!> \section arg_table_chem_ghg_lower_bc_init Argument Table
!! \htmlinclude chem_ghg_lower_bc_init.html
  subroutine chem_ghg_lower_bc_init( amIRoot, iulog, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active
    use chem_species_map,   only: chem_spc_cnst_ndx
    use prescribe_lower_boundary_conditions, only: lbc_initialized, lbc_species_count, &
                                                   lbc_species_name, lbc_activate_species

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=10), parameter :: rxt_tags(ngas) = &
         (/ 'n2o_loss  ', 'ch4_loss  ', 'cfc11_loss', 'cfc12_loss' /)
    integer :: ids(ngas)
    integer :: m, n, spc, handle
    character(len=*), parameter :: subname = 'chem_ghg_lower_bc_init: '

    errmsg = ''
    errflg = 0
    active = .false.
    file_claimed(:) = .false.
    mean_handle(:) = 0
    slot(:) = 0

    if( .not. chem_mechanism_is_active() ) return

    do m = 1, ngas
      ids(m) = mech%rxt_ndx( trim( rxt_tags(m) ) )
    end do
    if( all( ids < 1 ) ) return
    if( any( ids < 1 ) ) then
      errmsg = subname // 'mechanism "' // trim( mech%name ) // &
               '" tags only part of the n2o/ch4/cfc11/cfc12 loss reactions'
      errflg = 1
      return
    end if

    do m = 1, ngas
      spc = mech%spc_ndx( trim( gas_names(m) ) )
      if( spc > 0 ) slot(m) = chem_spc_cnst_ndx( spc )
      if( slot(m) < 1 ) then
        errmsg = subname // 'mechanism "' // trim( mech%name ) // &
                 '" carries the ghg loss reactions but species "' // &
                 trim( gas_names(m) ) // '" has no constituent'
        errflg = 1
        return
      end if
    end do
    active = .true.

    if( .not. lbc_initialized ) then
      errmsg = subname // 'prescribe_lower_boundary_conditions must precede ' // &
               'chem_ghg_lower_bc in the suite'
      errflg = 1
      return
    end if

    gas_loop: do m = 1, ngas
      do n = 1, lbc_species_count()
        if( trim( lbc_species_name( n ) ) == trim( gas_names(m) ) ) then
          file_claimed(m) = .true.
          cycle gas_loop
        end if
      end do
      if( trim( gas_names(m) ) == 'CFC11' ) then
        call lbc_activate_species( 'CFC11eq', handle )
        if( handle > 0 ) then
          mean_handle(m) = handle
          cycle gas_loop
        end if
      end if
      errmsg = subname // 'ghg species "' // trim( gas_names(m) ) // &
               '" has no flbc_list entry (for CFC11, CFC11eq also qualifies); ' // &
               'the chem_surfvals scenario namelist fallback of CAM is not ported'
      errflg = 1
      return
    end do gas_loop

    if( amIRoot ) then
      write(iulog,*) subname, 'bottom-two-level lower boundary pin:'
      do m = 1, ngas
        if( file_claimed(m) ) then
          write(iulog,*) '  ', trim( gas_names(m) ), ': copy the applied file value up one level'
        else
          write(iulog,*) '  ', trim( gas_names(m) ), ': fill both levels with the global mean'
        end if
      end do
    end if

  end subroutine chem_ghg_lower_bc_init

!> \section arg_table_chem_ghg_lower_bc_run Argument Table
!! \htmlinclude chem_ghg_lower_bc_run.html
  subroutine chem_ghg_lower_bc_run( ncol, pver, vmr_ws, errmsg, errflg )
    use prescribe_lower_boundary_conditions, only: lbc_global_mean_vmr

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(inout) :: vmr_ws(:,:,:)   ! workspace, constituent order [mol mol-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer         :: m
    real(kind_phys) :: gmean

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    do m = 1, ngas
      if( file_claimed(m) ) then
        vmr_ws(:ncol, pver-1, slot(m)) = vmr_ws(:ncol, pver, slot(m))
      else
        call lbc_global_mean_vmr( mean_handle(m), ncol, gmean, errmsg, errflg )
        if( errflg /= 0 ) return
        vmr_ws(:ncol, pver-1:pver, slot(m)) = gmean
      end if
    end do

  end subroutine chem_ghg_lower_bc_run

end module chem_ghg_lower_bc
