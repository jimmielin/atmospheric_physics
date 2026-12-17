module chem_photolysis_tuvx_map
!---------------------------------------------------------------------
! Photolysis from TUV-x for the active chemistry mechanism: maps the
! TUV-x rate constants, published in TUV-x's own ordering, onto slots
! 1:nphot of the rate array by reaction name.
!
! A mechanism photolysis tag takes the TUV-x reaction of the same name,
! or of its alias from the mechanism's photolysis alias table scaled by
! the alias multiplier. The mechanism alias wins over a same-named TUV-x
! reaction, so both photolysis providers honor the mechanism file.
!
! A tag TUV-x does not provide must be claimed at init by a scheme that
! computes it (chem_photolysis_tuvx_map_claim), listed after this one.
! An unclaimed tag stops the run: it would otherwise photolyze at zero.
!
! Not carried over from the lookup-table provider: its near-infrared
! addition to jho2no2_b, which lies outside the TUV-x wavelength grid.
!---------------------------------------------------------------------
  use ccpp_kinds,         only: kind_phys
  use chem_mechanism_mod, only: chem_rxt_tag_len

  implicit none
  private

  public :: chem_photolysis_tuvx_map_init
  public :: chem_photolysis_tuvx_map_run
  public :: chem_photolysis_tuvx_map_final
  public :: chem_photolysis_tuvx_map_claim

  character(len=*), parameter :: provider_name = 'tuvx'

  logical :: initialized = .false.   ! init phase has run
  logical :: active      = .false.   ! this scheme fills the photolysis slots

  character(len=chem_rxt_tag_len), allocatable :: slot_tag(:)   ! mechanism tag of each photolysis slot
  integer,                         allocatable :: src_ndx(:)    ! TUV-x rate feeding each slot, 0 if none
  real(kind_phys),                 allocatable :: src_scale(:)  ! multiplier on the TUV-x rate
  logical,                         allocatable :: claimed(:)    ! slot is filled by a later scheme

contains

!> \section arg_table_chem_photolysis_tuvx_map_init Argument Table
!! \htmlinclude chem_photolysis_tuvx_map_init.html
  subroutine chem_photolysis_tuvx_map_init( amIRoot, iulog, photolysis_provider, tuvx_names, &
       errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(in)  :: photolysis_provider   ! selected photolysis provider
    character(len=*), intent(in)  :: tuvx_names(:)         ! TUV-x reaction names, in rate ordering
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=*), parameter :: subname = 'chem_photolysis_tuvx_map_init: '
    character(len=chem_rxt_tag_len) :: source
    integer :: m, t, n_direct, n_alias, n_external

    errmsg = ''
    errflg = 0
    active = .false.
    initialized = .true.

    if( .not. chem_mechanism_is_active() ) return
    if( mech%nphot < 1 ) return

    if( trim( photolysis_provider ) /= provider_name ) then
       if( amIRoot .and. size( tuvx_names ) > 0 ) then
          write(iulog,'(a)') subname // 'NOTE: TUV-x is configured but chem_photolysis_provider = ' // &
               trim( photolysis_provider ) // '; its rates are computed and not used'
       end if
       return
    end if

    if( size( tuvx_names ) < 1 ) then
       errflg = 1
       errmsg = subname // 'chem_photolysis_provider = tuvx but TUV-x provides no rates; ' // &
            'set filename_of_tuvx_configuration and list musica_ccpp_photolysis before this scheme'
       return
    end if

    allocate( slot_tag(mech%nphot), src_ndx(mech%nphot), src_scale(mech%nphot), &
         claimed(mech%nphot), stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = subname // 'allocation failed: ' // trim( errmsg )
       return
    end if
    slot_tag(:)  = ' '
    src_ndx(:)   = 0
    src_scale(:) = 1._kind_phys
    claimed(:)   = .false.

    ! Photolysis reactions are slots 1:nphot; find the tag of each slot.
    do t = 1, mech%nrxt_tag
       m = mech%rxt_tag_map(t)
       if( m >= 1 .and. m <= mech%nphot ) slot_tag(m) = mech%rxt_tag(t)
    end do

    n_direct   = 0
    n_alias    = 0
    n_external = 0
    do m = 1, mech%nphot
       if( len_trim( slot_tag(m) ) == 0 ) then
          errflg = 1
          write(errmsg,'(a,i0,a)') subname // 'photolysis reaction ', m, &
               ' of mechanism ' // trim( mech%name ) // ' has no tag to map by'
          return
       end if

       call alias_source( m, source, src_scale(m), errmsg, errflg )
       if( errflg /= 0 ) return

       src_ndx(m) = findloc( tuvx_names == source, .true., dim=1 )

       if( src_ndx(m) == 0 ) then
          ! An alias names a TUV-x reaction by definition, so a missing
          ! alias source is a configuration error, not an external rate.
          if( source /= slot_tag(m) ) then
             errflg = 1
             errmsg = subname // 'tag ' // trim( slot_tag(m) ) // ' is aliased to ' // &
                  trim( source ) // ', which is not a reaction of the TUV-x configuration'
             return
          end if
          n_external = n_external + 1
       else if( source /= slot_tag(m) ) then
          n_alias = n_alias + 1
       else
          n_direct = n_direct + 1
       end if
    end do

    active = .true.

    if( amIRoot ) then
       write(iulog,'(a,i0,a,i0,a,i0,a,i0,a)') subname // 'mechanism ' // trim( mech%name ) // ': ', &
            mech%nphot, ' photolysis rates from TUV-x (', n_direct, ' direct, ', n_alias, &
            ' aliased, ', n_external, ' computed outside TUV-x)'
       call log_mapping( iulog, tuvx_names )
    end if

  end subroutine chem_photolysis_tuvx_map_init

  ! List every slot that is not fed by the TUV-x reaction of its own name.
  subroutine log_mapping( iulog, tuvx_names )
    integer,          intent(in) :: iulog
    character(len=*), intent(in) :: tuvx_names(:)

    integer :: m

    do m = 1, size( src_ndx )
       if( src_ndx(m) == 0 ) then
          write(iulog,'(a)') '    ' // trim( slot_tag(m) ) // ' -> computed outside TUV-x'
       else if( trim( tuvx_names(src_ndx(m)) ) /= trim( slot_tag(m) ) ) then
          write(iulog,'(a,es12.5,a)') '    ' // trim( slot_tag(m) ) // ' -> ', src_scale(m), &
               ' * ' // trim( tuvx_names(src_ndx(m)) )
       end if
    end do

  end subroutine log_mapping

  ! TUV-x reaction name and multiplier that feed photolysis slot m: the
  ! slot's own tag, or its alias from the mechanism's alias table.
  ! The two alias columns belong to the lookup-table short- and
  ! long-wavelength datasets; TUV-x has one rate per reaction, so they
  ! must not name different sources for the same tag.
  subroutine alias_source( m, source, scale, errmsg, errflg )
    use chem_mechanism_mod, only: mech

    integer,                         intent(in)  :: m
    character(len=chem_rxt_tag_len), intent(out) :: source
    real(kind_phys),                 intent(out) :: scale
    character(len=*),                intent(out) :: errmsg
    integer,                         intent(out) :: errflg

    logical :: aliased
    integer :: col

    errmsg  = ''
    errflg  = 0
    source  = slot_tag(m)
    scale   = 1._kind_phys
    aliased = .false.

    columns: do col = 1, size( mech%pht_alias, dim=2 )
       ! 'userdefined' marks a rate the lookup table computes specially,
       ! not an alias.
       if( len_trim( mech%pht_alias(m,col) ) == 0 ) cycle columns
       if( trim( mech%pht_alias(m,col) ) == 'userdefined' ) cycle columns
       if( aliased ) then
          if( trim( mech%pht_alias(m,col) ) /= trim( source ) .or. &
              abs( mech%pht_alias_mult(m,col) - scale ) > 0._kind_phys ) then
             errflg = 1
             errmsg = 'chem_photolysis_tuvx_map_init: tag ' // trim( slot_tag(m) ) // &
                  ' has two different photolysis aliases; cannot map it to one TUV-x reaction'
             return
          end if
       end if
       aliased = .true.
       source  = mech%pht_alias(m,col)
       scale   = mech%pht_alias_mult(m,col)
    end do columns

  end subroutine alias_source

!> \section arg_table_chem_photolysis_tuvx_map_run Argument Table
!! \htmlinclude chem_photolysis_tuvx_map_run.html
  subroutine chem_photolysis_tuvx_map_run( tuvx_rates, rate, errmsg, errflg )

    real(kind_phys),  intent(in)    :: tuvx_rates(:,:,:)  ! TUV-x rate constants, TUV-x ordering [s-1]
    real(kind_phys),  intent(inout) :: rate(:,:,:)        ! photolysis rates fill slots 1:nphot [s-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: m

    errmsg = ''
    errflg = 0

    if( .not. active ) return

    do m = 1, size( src_ndx )
       if( src_ndx(m) > 0 ) then
          rate(:,:,m) = src_scale(m) * tuvx_rates(:,:,src_ndx(m))
       else if( claimed(m) ) then
          ! The claiming scheme runs after this one and fills the slot.
          rate(:,:,m) = 0._kind_phys
       else
          errflg = 1
          errmsg = 'chem_photolysis_tuvx_map_run: photolysis tag ' // trim( slot_tag(m) ) // &
               ' is not a reaction of the TUV-x configuration and no scheme computes it'
          return
       end if
    end do

  end subroutine chem_photolysis_tuvx_map_run

!> \section arg_table_chem_photolysis_tuvx_map_final Argument Table
!! \htmlinclude chem_photolysis_tuvx_map_final.html
  subroutine chem_photolysis_tuvx_map_final( errmsg, errflg )

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( allocated( slot_tag ) )  deallocate( slot_tag )
    if( allocated( src_ndx ) )   deallocate( src_ndx )
    if( allocated( src_scale ) ) deallocate( src_scale )
    if( allocated( claimed ) )   deallocate( claimed )
    active      = .false.
    initialized = .false.

  end subroutine chem_photolysis_tuvx_map_final

  ! Claim a photolysis tag for a scheme that computes it outside TUV-x.
  ! Call from that scheme's init phase, with the scheme listed after this
  ! one in the suite. slot is the rate-array slot the caller must fill in
  ! its run phase, or 0 when it has nothing to do: TUV-x is not the
  ! selected provider, the mechanism lacks the tag, or TUV-x provides it.
  subroutine chem_photolysis_tuvx_map_claim( tag, slot, errmsg, errflg )

    character(len=*), intent(in)  :: tag
    integer,          intent(out) :: slot
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: m

    errmsg = ''
    errflg = 0
    slot   = 0

    ! Without this scheme's init the claim would be lost and the tag left
    ! unfilled, so a wrong suite order must not pass silently.
    if( .not. initialized ) then
       errflg = 1
       errmsg = 'chem_photolysis_tuvx_map_claim: list chem_photolysis_tuvx_map before the scheme ' // &
            'that computes ' // trim( tag )
       return
    end if
    if( .not. active ) return

    m = findloc( slot_tag == tag, .true., dim=1 )
    if( m > 0 ) then
       if( src_ndx(m) == 0 ) then
          claimed(m) = .true.
          slot = m
       end if
    end if

  end subroutine chem_photolysis_tuvx_map_claim

end module chem_photolysis_tuvx_map
