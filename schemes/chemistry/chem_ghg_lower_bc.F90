module chem_ghg_lower_bc
!---------------------------------------------------------------------
! Bottom-two-level lower boundary pin of the reduced ghg chemistry:
! the lower-boundary side of CAM's mo_ghg_chem (ghg_chem_set_flbc),
! running right after chem_fixed_lower_bc as CAM runs it right after
! flbc_set. chem_fixed_lower_bc must precede this scheme in the suite:
! the pin copies the file value it has placed at level pver.
! For each of N2O, CH4, CFC11 and CFC12:
! - listed in flbc_list: chem_fixed_lower_bc has set level pver from
!   the file, and that value is copied up to level pver-1;
! - not listed: both bottom levels are filled with the global mean
!   lower boundary value. For CFC11 that comes from the CFC11eq entry
!   (all minor halogens as equivalent CFC11, the CMIP simple-chemistry
!   convention); CAM routes the same value through chem_surfvals
!   f11vmr.
! A ghg gas with no flbc entry at all is an error: CAM falls back to
! the chem_surfvals scenario namelist values there, which this port
! does not carry - list the gas (or CFC11eq for CFC11) in flbc_list.
!
! Active only for a mechanism carrying the four ghg loss reactions,
! the same signature chem_ghg_rates keys on (the species alone do not
! suffice: the full-chemistry mechanisms carry all four species but
! solve them photochemically, with no pin). CAM aborts instead when
! the reactions are missing; here the mechanism packages share one
! executable, so a mechanism without ghg chemistry idles this scheme.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_ghg_lower_bc_init
  public :: chem_ghg_lower_bc_run

  integer, parameter :: ngas = 4
  ! CAM mo_ghg_chem pin order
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
        ! the CMIP simple-chemistry convention lists CFC11eq instead of CFC11;
        ! activating it claims the entry this scheme applies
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
        ! chem_fixed_lower_bc has already placed the lower-boundary-file
        ! value at level pver
        vmr_ws(:ncol, pver-1, slot(m)) = vmr_ws(:ncol, pver, slot(m))
      else
        call lbc_global_mean_vmr( mean_handle(m), ncol, gmean, errmsg, errflg )
        if( errflg /= 0 ) return
        vmr_ws(:ncol, pver-1:pver, slot(m)) = gmean
      end if
    end do

  end subroutine chem_ghg_lower_bc_run

end module chem_ghg_lower_bc
