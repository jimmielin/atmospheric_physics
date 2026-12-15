module chem_species_map
!---------------------------------------------------------------------
! Maps active mechanism solution species to CCPP constituent indices at
! init and marks their roles in vmr_slot_kind.
!
! Every solution species except H2O must be registered with a molar mass
! matching mech%adv_mass (CCPP does not compare molar masses across
! duplicate registrations, so mismatches are caught here). H2O maps to
! the host water vapor constituent.
!---------------------------------------------------------------------
  implicit none
  private

  public :: chem_species_map_init

  ! constituent index of each mechanism species (mech%nspecies)
  integer, allocatable, public, protected :: chem_spc_cnst_ndx(:)
  ! mechanism index of H2O, 0 when the mechanism has no H2O
  integer, public, protected :: chem_h2o_spc_ndx = 0

  character(len=*), parameter :: host_water_vapor = &
       'water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water'

contains

!> \section arg_table_chem_species_map_init Argument Table
!! \htmlinclude chem_species_map_init.html
  subroutine chem_species_map_init( amIRoot, iulog, num_q, const_props, vmr_slot_kind, &
       errmsg, errflg )
    use ccpp_kinds,                only: kind_phys
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
    use ccpp_scheme_utils,         only: ccpp_constituent_index
    use ccpp_chem_utils,           only: chem_molar_mass_kgmol
    use chem_mechanism_mod,        only: mech, chem_mechanism_is_active
    use chem_vmr_workspace,        only: chem_vmr_mark_slot, &
                                         CHEM_VMR_SLOT_SOLVED, CHEM_VMR_SLOT_INVARIANT

    logical,                           intent(in)  :: amIRoot
    integer,                           intent(in)  :: iulog
    integer,                           intent(in)  :: num_q
    type(ccpp_constituent_prop_ptr_t), intent(in)  :: const_props(:)   ! (num_q)
    integer,                           intent(inout) :: vmr_slot_kind(:) ! (num_q) workspace role
    character(len=*),                  intent(out) :: errmsg
    integer,                           intent(out) :: errflg

    integer         :: m, idx
    real(kind_phys) :: mw_registered, mw_mechanism

    errmsg = ''
    errflg = 0

    if( allocated( chem_spc_cnst_ndx ) ) deallocate( chem_spc_cnst_ndx )
    chem_h2o_spc_ndx = 0

    ! no mechanism selected: an empty map, the chemistry schemes stay idle
    if( .not. chem_mechanism_is_active() ) then
       allocate( chem_spc_cnst_ndx(0) )
       return
    end if

    allocate( chem_spc_cnst_ndx(mech%nspecies) )
    chem_spc_cnst_ndx(:) = 0

    do m = 1, mech%nspecies
       if( trim( mech%species(m) ) == 'H2O' ) then
          chem_h2o_spc_ndx = m
          call ccpp_constituent_index( host_water_vapor, idx, errflg, errmsg )
          if( errflg /= 0 ) return
          if( idx < 1 .or. idx > num_q ) then
             errflg = 1
             errmsg = 'chem_species_map_init: host water vapor constituent ' // host_water_vapor // &
                  ' not found for mechanism species H2O'
             return
          end if
          chem_spc_cnst_ndx(m) = idx
          cycle
       end if

       call ccpp_constituent_index( trim( mech%species(m) ), idx, errflg, errmsg )
       if( errflg /= 0 ) return
       if( idx < 1 .or. idx > num_q ) then
          errflg = 1
          errmsg = 'chem_species_map_init: species ' // trim( mech%species(m) ) // ' of mechanism ' // &
               trim( mech%name ) // ' is not a registered constituent'
          return
       end if
       chem_spc_cnst_ndx(m) = idx

       call const_props(idx)%molar_mass( mw_registered, errflg, errmsg )
       if( errflg /= 0 ) return
       mw_mechanism = chem_molar_mass_kgmol( mech%adv_mass(m) )
       if( mw_registered /= mw_mechanism ) then
          errflg = 1
          write(errmsg,'(a,es23.16,a,es23.16,a)') 'chem_species_map_init: molar mass of ' // &
               trim( mech%species(m) ) // ' registered as ', mw_registered, &
               ' kg mol-1 but mechanism ' // trim( mech%name ) // ' has ', mw_mechanism, &
               ' kg mol-1 (adv_mass)'
          return
       end if
    end do

    ! Mark VMR workspace roles: solution species (except H2O) are SOLVED;
    ! constituent-backed invariants (prescribed oxidants) are INVARIANT.
    do m = 1, mech%nspecies
       if( m == chem_h2o_spc_ndx ) cycle
       call chem_vmr_mark_slot( vmr_slot_kind, chem_spc_cnst_ndx(m), &
            CHEM_VMR_SLOT_SOLVED, 'chem_species_map', errmsg, errflg )
       if( errflg /= 0 ) return
    end do
    do m = 1, mech%ninv
       call ccpp_constituent_index( trim( mech%invariants(m) ), idx, errflg, errmsg )
       if( errflg /= 0 ) return
       if( idx > 0 ) then
          ! Another parameterization may register a constituent under an
          ! invariant's name for its own use (e.g. the prescribed radiative O2,
          ! which carries no molar mass).
          ! Only a constituent with a registered molar mass can back an
          ! invariant slot: the MMR-to-VMR conversion needs the mass, and the
          ! chemistry-facing data constituents (prescribed oxidants) always
          ! register one. Unbacked invariants are computed by chem_setinv.
          call const_props(idx)%molar_mass( mw_registered, errflg, errmsg )
          if( errflg /= 0 ) return
          if( mw_registered > 1.0e30_kind_phys ) cycle
          call chem_vmr_mark_slot( vmr_slot_kind, idx, &
               CHEM_VMR_SLOT_INVARIANT, 'chem_species_map', errmsg, errflg )
          if( errflg /= 0 ) return
       end if
    end do

    if( amIRoot ) then
       write(iulog,'(a,i0,a)') 'chem_species_map: mapped ', mech%nspecies, &
            ' species of mechanism ' // trim( mech%name ) // ' to constituents'
    end if

  end subroutine chem_species_map_init

end module chem_species_map
