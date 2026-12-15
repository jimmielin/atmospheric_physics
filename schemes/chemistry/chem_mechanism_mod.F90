module chem_mechanism_mod
!---------------------------------------------------------------------
! Active MOZART/chem_proc gas-phase chemistry mechanism descriptor.
!
! `mozart_mechanism_t` holds the generated mechanism metadata (species,
! invariants, reaction tags, photolysis aliases, external forcing tables)
! and procedure pointers to the chem_proc-generated rate and solver
! kernels.
!
! The active mechanism is instantiated during the register phase through
! the `chem_mechanism_create` submodule procedure, which the host build
! system generates for whichever mechanisms are compiled into the binary.
! Stored as protected module state `mech` because CCPP does not thread
! mechanism descriptors through the argument table.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: mozart_mechanism_t
  public :: mozart_mechanism_define_i
  public :: mozart_mechanism_create
  public :: chem_mechanism_create
  public :: chem_mechanism_activate
  public :: chem_mechanism_is_active
  public :: chem_mechanism_reset
  public :: mech

  integer, parameter, public :: chem_mech_name_len = 32
  integer, parameter, public :: chem_spc_name_len  = 16
  integer, parameter, public :: chem_rxt_tag_len   = 32

  abstract interface
     ! Temperature and density dependent rate constants (mo_setrxt)
     subroutine setrxt_i( ncol, nlev, nrxt, rate, temp, m )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nrxt
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: temp(ncol,nlev)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine setrxt_i

     ! Rate constants restricted to levels 1:kbot (WACCM heating rates)
     subroutine setrxt_hrates_i( ncol, nlev, nrxt, kbot, rate, temp, m )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nrxt, kbot
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: temp(ncol,nlev)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine setrxt_hrates_i

     ! Fold invariant densities into the rate constants (mo_adjrxt)
     subroutine adjrxt_i( ncol, nlev, nrxt, ninv, rate, inv, m )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nrxt, ninv
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: inv(ncol,nlev,ninv)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine adjrxt_i

     ! Fold invariant densities into the photolysis rates (mo_phtadj)
     subroutine phtadj_i( ncol, nlev, nphot, ninv, p_rate, inv, m )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nphot, ninv
       real(kind_phys), intent(inout) :: p_rate(ncol,nlev,nphot)
       real(kind_phys), intent(in)    :: inv(ncol,nlev,ninv)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine phtadj_i

     ! Reaction rates from rate constants and concentrations (mo_rxt_rates_conv)
     subroutine set_rates_i( ncol, nlev, nrxt, nspc, rxt_rates, sol )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nrxt, nspc
       real(kind_phys), intent(inout) :: rxt_rates(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: sol(ncol,nlev,nspc)
     end subroutine set_rates_i

     ! Implicit solver tolerances; call once after the descriptor is filled
     subroutine imp_slv_inti_i()
       implicit none
     end subroutine imp_slv_inti_i

     ! Implicit (Newton-Raphson backward Euler) solver (mo_imp_sol)
     subroutine imp_sol_i( ncol, nlev, nspc, nrxt, nextfrc, ncls, base_sol, reaction_rates, &
                           het_rates, extfrc, delt, prod_out, loss_out, nfail_step, nfail_cell )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nspc, nrxt, nextfrc, ncls
       real(kind_phys), intent(inout) :: base_sol(ncol,nlev,nspc)
       real(kind_phys), intent(in)    :: reaction_rates(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: het_rates(ncol,nlev,nspc)
       real(kind_phys), intent(in)    :: extfrc(ncol,nlev,nextfrc)
       real(kind_phys), intent(in)    :: delt
       real(kind_phys), intent(out)   :: prod_out(ncol,nlev,ncls)
       real(kind_phys), intent(out)   :: loss_out(ncol,nlev,ncls)
       integer,         intent(out)   :: nfail_step, nfail_cell
     end subroutine imp_sol_i

     ! Explicit (forward Euler) solver below the chemistry tropopause (mo_exp_sol)
     subroutine exp_sol_i( ncol, nlev, nspc, nrxt, nextfrc, ncls, base_sol, reaction_rates, &
                           het_rates, extfrc, delt, ltrop, prod_out, loss_out )
       import :: kind_phys
       implicit none
       integer,         intent(in)    :: ncol, nlev, nspc, nrxt, nextfrc, ncls
       real(kind_phys), intent(inout) :: base_sol(ncol,nlev,nspc)
       real(kind_phys), intent(in)    :: reaction_rates(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: het_rates(ncol,nlev,nspc)
       real(kind_phys), intent(in)    :: extfrc(ncol,nlev,nextfrc)
       real(kind_phys), intent(in)    :: delt
       integer,         intent(in)    :: ltrop(ncol)
       real(kind_phys), intent(out)   :: prod_out(ncol,nlev,ncls)
       real(kind_phys), intent(out)   :: loss_out(ncol,nlev,ncls)
     end subroutine exp_sol_i
  end interface

  type :: mozart_mechanism_t
     character(len=chem_mech_name_len) :: name = ''
     logical :: is_vector = .false.
     integer :: veclen    = 1     ! vector block length (1 for the scalar solver)
     integer :: nspecies  = 0     ! solution species (gas_pcnst)
     integer :: nslvd     = 0     ! short-lived, not advected, species
     integer :: nrxt      = 0     ! reactions (rxntot); photolysis occupies slots 1:nphot
     integer :: nphot     = 0     ! photolysis reactions
     integer :: ninv      = 0     ! invariant species (nfs)
     integer :: nextfrc   = 0     ! externally forced species (extcnt)
     integer :: nexplicit = 0     ! explicit-class species (clscnt1)
     integer :: nimplicit = 0     ! implicit-class species (clscnt4)
     integer :: nzcnt     = 0     ! non-zero Jacobian entries
     integer :: nabscol   = 0     ! absorbing column densities for photolysis (O3, O2)
     integer :: indexm    = 0     ! invariant index of total density
     integer :: indexh2o  = 0     ! invariant index of water vapor (0 if none)
     integer :: nrxt_tag  = 0     ! tagged reactions
     integer :: ncph      = 0     ! reactions with chemical potential heating
     character(len=chem_spc_name_len), allocatable :: species(:)          ! solsym
     character(len=chem_spc_name_len), allocatable :: slvd(:)             ! short-lived names
     character(len=chem_spc_name_len), allocatable :: invariants(:)       ! inv_lst
     character(len=chem_spc_name_len), allocatable :: extfrc(:)           ! extfrc_lst
     logical,                          allocatable :: frc_from_dataset(:)
     real(kind_phys),                  allocatable :: adv_mass(:)         ! g mol-1
     real(kind_phys),                  allocatable :: crb_mass(:)         ! carbon mass, g mol-1
     real(kind_phys),                  allocatable :: fix_mass(:)         ! invariant masses, g mol-1
     character(len=chem_rxt_tag_len),  allocatable :: rxt_tag(:)          ! rxt_tag_lst
     integer,                          allocatable :: rxt_tag_map(:)      ! tag -> reaction index
     character(len=chem_spc_name_len), allocatable :: pht_alias(:,:)      ! (nphot,2)
     real(kind_phys),                  allocatable :: pht_alias_mult(:,:) ! (nphot,2)
     integer,                          allocatable :: cph_rid(:)
     real(kind_phys),                  allocatable :: cph_enthalpy(:)
     integer,                          allocatable :: num_rnts(:)         ! reactant count per gas-phase reaction
     integer,                          allocatable :: clsmap(:,:)         ! (nspecies,5): class member -> species
     integer,                          allocatable :: permute(:,:)        ! (nspecies,5): class member -> solver slot
     integer                                       :: clscnt(5) = 0
     integer                                       :: cls_rxt_cnt(4,5) = 0
     procedure(setrxt_i),        pointer, nopass :: setrxt_fn        => null()
     procedure(setrxt_hrates_i), pointer, nopass :: setrxt_hrates_fn => null()
     procedure(adjrxt_i),        pointer, nopass :: adjrxt_fn        => null()
     procedure(phtadj_i),        pointer, nopass :: phtadj_fn        => null()
     procedure(set_rates_i),     pointer, nopass :: set_rates_fn     => null()
     procedure(imp_slv_inti_i),  pointer, nopass :: imp_slv_inti_fn  => null()
     procedure(imp_sol_i),       pointer, nopass :: imp_sol_fn       => null()
     procedure(exp_sol_i),       pointer, nopass :: exp_sol_fn       => null()
   contains
     ! Name/index lookups
     procedure :: spc_ndx        => chem_mech_spc_ndx
     procedure :: inv_ndx        => chem_mech_inv_ndx
     procedure :: extfrc_ndx     => chem_mech_extfrc_ndx
     procedure :: rxt_ndx        => chem_mech_rxt_ndx
     procedure :: is_short_lived => chem_mech_is_short_lived
  end type mozart_mechanism_t

  abstract interface
     ! The single public routine of a chem_proc-generated <mech>_chem_mechanism module
     subroutine mozart_mechanism_define_i( mech, errmsg, errflg )
       import :: mozart_mechanism_t
       implicit none
       type(mozart_mechanism_t), intent(inout) :: mech
       character(len=*),         intent(out)   :: errmsg
       integer,                  intent(out)   :: errflg
     end subroutine mozart_mechanism_define_i
  end interface

  ! Factory submodule procedure generated by the host build system (e.g. cam_autogen.py)
  ! for the mechanisms compiled into this executable.
  interface
     module subroutine chem_mechanism_create( name, mech_out, errmsg, errflg )
       implicit none
       character(len=*),                      intent(in)  :: name
       type(mozart_mechanism_t), allocatable, intent(out) :: mech_out
       character(len=*),                      intent(out) :: errmsg
       integer,                               intent(out) :: errflg
     end subroutine chem_mechanism_create
  end interface

  ! The active mechanism, instantiated at the register phase
  type(mozart_mechanism_t), allocatable, protected :: mech

contains

  ! Construct a MOZART/chem_proc mechanism instance from its generated define routine.
  ! Called by the host-generated chem_mechanism_registry_sub submodule.
  subroutine mozart_mechanism_create( name, define, mech_out, errmsg, errflg )
    character(len=*),                      intent(in)  :: name
    procedure(mozart_mechanism_define_i)               :: define
    type(mozart_mechanism_t), allocatable, intent(out) :: mech_out
    character(len=*),                      intent(out) :: errmsg
    integer,                               intent(out) :: errflg

    errmsg = ''
    errflg = 0

    allocate( mech_out, stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = 'mozart_mechanism_create: allocation failed for mechanism ' // trim( name ) // ': ' // trim( errmsg )
       return
    end if

    call define( mech_out, errmsg, errflg )
    if( errflg /= 0 ) then
       deallocate( mech_out )
       return
    end if

    if( trim( mech_out%name ) /= trim( name ) ) then
       errflg = 1
       errmsg = 'mozart_mechanism_create: package ' // trim( mech_out%name ) // &
            ' was created under the name ' // trim( name )
       deallocate( mech_out )
       return
    end if

    call validate_mechanism_kernels( mech_out, errmsg, errflg )
    if( errflg /= 0 ) then
       deallocate( mech_out )
       return
    end if

  end subroutine mozart_mechanism_create

  ! Verify that every kernel procedure pointer required by the mechanism's
  ! dimensions was bound by its generated define routine, so callers never
  ! dereference a null pointer or silently skip a required step.
  pure subroutine validate_mechanism_kernels( m, errmsg, errflg )
    type(mozart_mechanism_t), intent(in)  :: m
    character(len=*),         intent(out) :: errmsg
    integer,                  intent(out) :: errflg

    character(len=32) :: missing

    errmsg  = ''
    errflg  = 0
    missing = ''

    if( .not. associated( m%setrxt_fn ) ) then
       missing = 'setrxt_fn'
    else if( .not. associated( m%adjrxt_fn ) ) then
       missing = 'adjrxt_fn'
    else if( .not. associated( m%set_rates_fn ) ) then
       missing = 'set_rates_fn'
    else if( m%nphot > 0 .and. .not. associated( m%phtadj_fn ) ) then
       missing = 'phtadj_fn'
    else if( m%nimplicit > 0 .and. .not. associated( m%imp_slv_inti_fn ) ) then
       missing = 'imp_slv_inti_fn'
    else if( m%nimplicit > 0 .and. .not. associated( m%imp_sol_fn ) ) then
       missing = 'imp_sol_fn'
    else if( m%nexplicit > 0 .and. .not. associated( m%exp_sol_fn ) ) then
       missing = 'exp_sol_fn'
    end if

    if( len_trim( missing ) > 0 ) then
       errflg = 1
       errmsg = 'chem_mechanism_mod: mechanism ' // trim( m%name ) // &
            ' did not bind required kernel procedure pointer ' // trim( missing )
    end if

  end subroutine validate_mechanism_kernels

  ! Instantiate the named mechanism and build its CCPP constituent list.
  ! H2O maps to the host water vapor constituent rather than registering a new
  ! one. Overlapping aerosol species merge with MAM registration (molar mass
  ! agreement is verified in chem_species_map).
  subroutine chem_mechanism_activate( name, constituent_props, errmsg, errflg )
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use ccpp_chem_utils,           only: chem_constituent_qmin, chem_molar_mass_kgmol

    character(len=*),                     intent(in)  :: name
    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    character(len=*),                     intent(out) :: errmsg
    integer,                              intent(out) :: errflg

    integer :: m, n, ncnst
    character(len=16) :: units, kind_of_ratio

    errmsg = ''
    errflg = 0

    if( chem_mechanism_is_active() ) then
       errflg = 1
       errmsg = 'chem_mechanism_activate: mechanism ' // trim( mech%name ) // &
            ' is already active; cannot also activate ' // trim( name ) // &
            '. The chem_mechanism namelist variable selects exactly one.'
       return
    end if

    call chem_mechanism_create( trim( name ), mech, errmsg, errflg )
    if( errflg /= 0 ) then
       if( allocated( mech ) ) deallocate( mech )
       return
    end if

    if( .not. allocated( mech ) ) then
       errflg = 1
       errmsg = 'chem_mechanism_activate: factory returned unallocated mechanism for ' // trim( name )
       return
    end if

    ncnst = 0
    do m = 1, mech%nspecies
       if( .not. is_water( mech%species(m) ) ) ncnst = ncnst + 1
    end do
    allocate( constituent_props(ncnst), stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) return

    n = 0
    do m = 1, mech%nspecies
       if( is_water( mech%species(m) ) ) cycle
       n = n + 1
       if( is_number( mech%species(m) ) ) then
          units = 'kg-1'
          kind_of_ratio = 'number'
       else
          units = 'kg kg-1'
          kind_of_ratio = 'mass'
       end if
       call constituent_props(n)%instantiate( &
            std_name          = trim( mech%species(m) ), &
            long_name         = trim( kind_of_ratio ) // ' mixing ratio ' // trim( mech%species(m) ), &
            diag_name         = trim( mech%species(m) ), &
            units             = trim( units ), &
            vertical_dim      = 'vertical_layer_dimension', &
            advected          = .not. mech%is_short_lived( mech%species(m) ), &
            min_value         = chem_constituent_qmin( trim( mech%species(m) ) ), &
            molar_mass        = chem_molar_mass_kgmol( mech%adv_mass(m) ), &
            mixing_ratio_type = 'dry', &
            errcode           = errflg, &
            errmsg            = errmsg )
       if( errflg /= 0 ) return
    end do

  end subroutine chem_mechanism_activate

  pure logical function chem_mechanism_is_active()
    chem_mechanism_is_active = .false.
    if( allocated( mech ) ) then
       chem_mechanism_is_active = len_trim( mech%name ) > 0
    end if
  end function chem_mechanism_is_active

  ! Release the active mechanism (final phase and unit tests activating several in turn)
  subroutine chem_mechanism_reset()
    if( allocated( mech ) ) deallocate( mech )
  end subroutine chem_mechanism_reset

  pure logical function is_water( name )
    character(len=*), intent(in) :: name
    is_water = trim( name ) == 'H2O'
  end function is_water

  pure logical function is_number( name )
    character(len=*), intent(in) :: name
    is_number = name(1:min(5, len(name))) == 'num_a'
  end function is_number

  !--------------------------------------------------------------------
  ! Name lookups (return 1-based index, or 0 if absent).
  !--------------------------------------------------------------------

  pure integer function chem_mech_spc_ndx( this, spc_name, ignore_case ) result( ndx )
    use atmos_phys_string_utils, only: to_upper
    class(mozart_mechanism_t), intent(in) :: this
    character(len=*),          intent(in) :: spc_name
    logical, optional,         intent(in) :: ignore_case

    integer :: m
    logical :: fold

    fold = .false.
    if( present( ignore_case ) ) fold = ignore_case
    ndx = 0
    do m = 1, this%nspecies
       if( fold ) then
          if( to_upper( trim( spc_name ) ) == to_upper( trim( this%species(m) ) ) ) then
             ndx = m
             exit
          end if
       else
          if( trim( spc_name ) == trim( this%species(m) ) ) then
             ndx = m
             exit
          end if
       end if
    end do
  end function chem_mech_spc_ndx

  pure integer function chem_mech_inv_ndx( this, inv_name ) result( ndx )
    class(mozart_mechanism_t), intent(in) :: this
    character(len=*),          intent(in) :: inv_name
    integer :: m
    ndx = 0
    do m = 1, this%ninv
       if( trim( inv_name ) == trim( this%invariants(m) ) ) then
          ndx = m
          exit
       end if
    end do
  end function chem_mech_inv_ndx

  pure integer function chem_mech_extfrc_ndx( this, frc_name ) result( ndx )
    class(mozart_mechanism_t), intent(in) :: this
    character(len=*),          intent(in) :: frc_name
    integer :: m
    ndx = 0
    do m = 1, this%nextfrc
       if( trim( frc_name ) == trim( this%extfrc(m) ) ) then
          ndx = m
          exit
       end if
    end do
  end function chem_mech_extfrc_ndx

  ! Reaction index of a tag, 0 when absent (rxt_tag_map resolves the slot)
  pure integer function chem_mech_rxt_ndx( this, tag ) result( ndx )
    class(mozart_mechanism_t), intent(in) :: this
    character(len=*),          intent(in) :: tag
    integer :: m
    ndx = 0
    do m = 1, this%nrxt_tag
       if( trim( tag ) == trim( this%rxt_tag(m) ) ) then
          ndx = this%rxt_tag_map(m)
          exit
       end if
    end do
  end function chem_mech_rxt_ndx

  pure logical function chem_mech_is_short_lived( this, spc_name ) result( slvd )
    class(mozart_mechanism_t), intent(in) :: this
    character(len=*),          intent(in) :: spc_name
    integer :: m
    slvd = .false.
    do m = 1, this%nslvd
       if( trim( spc_name ) == trim( this%slvd(m) ) ) then
          slvd = .true.
          exit
       end if
    end do
  end function chem_mech_is_short_lived

end module chem_mechanism_mod
