module chem_mechanism_mod
!---------------------------------------------------------------------
! Active gas-phase chemistry mechanism descriptor and polymorphic solver
! interface.
!
! `chem_mechanism_t` is the abstract base class holding mechanism metadata
! (species, invariants, reaction tags, photolysis aliases, external forcing
! tables) and solver lifecycle hooks (`solver_init`, `solver_run`,
! `solver_final`) plus optional rate-kernel hooks (`setrxt`, `adjrxt`,
! `phtadj`, ...) that default to no-op stubs so backends like MUSICA/MICM
! only override what they need.
!
! `mozart_mechanism_t` extends `chem_mechanism_t` to wrap chem_proc-generated
! MOZART/CAM-chem kernel packages via procedure pointers.
!
! The active mechanism is instantiated during the register phase through
! the `chem_mechanism_create` submodule procedure, which the host build
! system generates for whichever mechanisms are compiled into the binary.
!
! Stored as protected module state because CCPP cannot pass polymorphic
! derived types across the argument table. Stateful solver hooks
! (`intent(inout) :: this`) are dispatched via `chem_mechanism_solver_*`
! inside this module so `mech` remains protected from external mutation.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_mechanism_t
  public :: mozart_mechanism_t
  public :: mozart_mechanism_define_i
  public :: mozart_mechanism_create
  public :: chem_mechanism_create
  public :: chem_mechanism_activate
  public :: chem_mechanism_is_active
  public :: chem_mechanism_solver_init
  public :: chem_mechanism_solver_run
  public :: chem_mechanism_solver_final
  public :: chem_mechanism_reset
  public :: mech

  integer, parameter, public :: chem_mech_name_len = 32
  integer, parameter, public :: chem_spc_name_len  = 16
  integer, parameter, public :: chem_rxt_tag_len   = 32

  abstract interface
     ! Temperature and density dependent rate constants (mo_setrxt)
     subroutine setrxt_i( ncol, nlev, nrxt, rate, temp, m )
       import :: kind_phys
       integer,         intent(in)    :: ncol, nlev, nrxt
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: temp(ncol,nlev)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine setrxt_i

     ! Rate constants restricted to levels 1:kbot (WACCM heating rates)
     subroutine setrxt_hrates_i( ncol, nlev, nrxt, kbot, rate, temp, m )
       import :: kind_phys
       integer,         intent(in)    :: ncol, nlev, nrxt, kbot
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: temp(ncol,nlev)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine setrxt_hrates_i

     ! Fold invariant densities into the rate constants (mo_adjrxt)
     subroutine adjrxt_i( ncol, nlev, nrxt, ninv, rate, inv, m )
       import :: kind_phys
       integer,         intent(in)    :: ncol, nlev, nrxt, ninv
       real(kind_phys), intent(inout) :: rate(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: inv(ncol,nlev,ninv)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine adjrxt_i

     ! Fold invariant densities into the photolysis rates (mo_phtadj)
     subroutine phtadj_i( ncol, nlev, nphot, ninv, p_rate, inv, m )
       import :: kind_phys
       integer,         intent(in)    :: ncol, nlev, nphot, ninv
       real(kind_phys), intent(inout) :: p_rate(ncol,nlev,nphot)
       real(kind_phys), intent(in)    :: inv(ncol,nlev,ninv)
       real(kind_phys), intent(in)    :: m(ncol,nlev)
     end subroutine phtadj_i

     ! Reaction rates from rate constants and concentrations (mo_rxt_rates_conv)
     subroutine set_rates_i( ncol, nlev, nrxt, nspc, rxt_rates, sol )
       import :: kind_phys
       integer,         intent(in)    :: ncol, nlev, nrxt, nspc
       real(kind_phys), intent(inout) :: rxt_rates(ncol,nlev,nrxt)
       real(kind_phys), intent(in)    :: sol(ncol,nlev,nspc)
     end subroutine set_rates_i

     ! Implicit solver tolerances; call once after the descriptor is filled
     subroutine imp_slv_inti_i()
     end subroutine imp_slv_inti_i

     ! Implicit (Newton-Raphson backward Euler) solver (mo_imp_sol)
     subroutine imp_sol_i( ncol, nlev, nspc, nrxt, nextfrc, ncls, base_sol, reaction_rates, &
                           het_rates, extfrc, delt, prod_out, loss_out, nfail_step, nfail_cell )
       import :: kind_phys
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

  type, abstract :: chem_mechanism_t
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
   contains
     ! Name/index lookups
     procedure :: spc_ndx        => chem_mech_spc_ndx
     procedure :: inv_ndx        => chem_mech_inv_ndx
     procedure :: extfrc_ndx     => chem_mech_extfrc_ndx
     procedure :: rxt_ndx        => chem_mech_rxt_ndx
     procedure :: is_short_lived => chem_mech_is_short_lived
     ! Optional rate-constant hooks (default to stubs for solvers that compute thermal rates internally)
     procedure :: setrxt         => chem_mech_setrxt_stub
     procedure :: setrxt_hrates  => chem_mech_setrxt_hrates_stub
     procedure :: adjrxt         => chem_mech_adjrxt_stub
     procedure :: phtadj         => chem_mech_phtadj_stub
     procedure :: set_rates      => chem_mech_set_rates_stub
     ! Solver lifecycle hooks
     procedure :: solver_init    => chem_mech_solver_init_stub
     procedure(chem_mech_solver_run_i), deferred :: solver_run
     procedure :: solver_final   => chem_mech_solver_final_stub
  end type chem_mechanism_t

  type, extends(chem_mechanism_t) :: mozart_mechanism_t
     procedure(setrxt_i),        pointer, nopass :: setrxt_fn        => null()
     procedure(setrxt_hrates_i), pointer, nopass :: setrxt_hrates_fn => null()
     procedure(adjrxt_i),        pointer, nopass :: adjrxt_fn        => null()
     procedure(phtadj_i),        pointer, nopass :: phtadj_fn        => null()
     procedure(set_rates_i),     pointer, nopass :: set_rates_fn     => null()
     procedure(imp_slv_inti_i),  pointer, nopass :: imp_slv_inti_fn  => null()
     procedure(imp_sol_i),       pointer, nopass :: imp_sol_fn       => null()
     procedure(exp_sol_i),       pointer, nopass :: exp_sol_fn       => null()
   contains
     procedure :: setrxt        => mozart_mech_setrxt
     procedure :: setrxt_hrates => mozart_mech_setrxt_hrates
     procedure :: adjrxt        => mozart_mech_adjrxt
     procedure :: phtadj        => mozart_mech_phtadj
     procedure :: set_rates     => mozart_mech_set_rates
     procedure :: solver_init   => mozart_mech_solver_init
     procedure :: solver_run    => mozart_mech_solver_run
  end type mozart_mechanism_t

  abstract interface
     ! Deferred solver step implemented by every mechanism backend
     subroutine chem_mech_solver_run_i( this, ncol, nlev, dt, temp, pmid, invariants, &
                                        rate, extfrc, vmr, prod_out, loss_out, &
                                        nfail_step, nfail_cell, errmsg, errflg )
       import :: chem_mechanism_t, kind_phys
       class(chem_mechanism_t), intent(inout) :: this
       integer,                 intent(in)    :: ncol, nlev
       real(kind_phys),         intent(in)    :: dt
       real(kind_phys),         intent(in)    :: temp(:,:)
       real(kind_phys),         intent(in)    :: pmid(:,:)
       real(kind_phys),         intent(in)    :: invariants(:,:,:)
       real(kind_phys),         intent(in)    :: rate(:,:,:)
       real(kind_phys),         intent(in)    :: extfrc(:,:,:)
       real(kind_phys),         intent(inout) :: vmr(:,:,:)
       real(kind_phys),         intent(out)   :: prod_out(:,:,:)
       real(kind_phys),         intent(out)   :: loss_out(:,:,:)
       integer,                 intent(out)   :: nfail_step, nfail_cell
       character(len=*),        intent(out)   :: errmsg
       integer,                 intent(out)   :: errflg
     end subroutine chem_mech_solver_run_i

     ! The single public routine of a chem_proc-generated <mech>_chem_mechanism module
     subroutine mozart_mechanism_define_i( mech, errmsg, errflg )
       import :: mozart_mechanism_t
       type(mozart_mechanism_t), intent(inout) :: mech
       character(len=*),         intent(out)   :: errmsg
       integer,                  intent(out)   :: errflg
     end subroutine mozart_mechanism_define_i
  end interface

  ! Factory submodule procedure generated by the host build system (e.g. cam_autogen.py)
  ! for the mechanisms compiled into this executable.
  interface
     module subroutine chem_mechanism_create( name, mech_out, errmsg, errflg )
       character(len=*),                     intent(in)  :: name
       class(chem_mechanism_t), allocatable, intent(out) :: mech_out
       character(len=*),                     intent(out) :: errmsg
       integer,                              intent(out) :: errflg
     end subroutine chem_mechanism_create
  end interface

  ! The active mechanism, instantiated at the register phase
  class(chem_mechanism_t), allocatable, protected :: mech

contains

  ! Construct a MOZART/chem_proc mechanism instance from its generated define routine.
  ! Called by the host-generated chem_mechanism_registry_sub submodule.
  subroutine mozart_mechanism_create( name, define, mech_out, errmsg, errflg )
    character(len=*),                     intent(in)  :: name
    procedure(mozart_mechanism_define_i)              :: define
    class(chem_mechanism_t), allocatable, intent(out) :: mech_out
    character(len=*),                     intent(out) :: errmsg
    integer,                              intent(out) :: errflg

    errmsg = ''
    errflg = 0

    allocate( mozart_mechanism_t :: mech_out, stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = 'mozart_mechanism_create: allocation failed for mechanism ' // trim( name ) // ': ' // trim( errmsg )
       return
    end if

    select type( mech_out )
    type is( mozart_mechanism_t )
       call define( mech_out, errmsg, errflg )
       if( errflg /= 0 ) return
    end select

    if( trim( mech_out%name ) /= trim( name ) ) then
       errflg = 1
       errmsg = 'mozart_mechanism_create: package ' // trim( mech_out%name ) // &
            ' was created under the name ' // trim( name )
       deallocate( mech_out )
       return
    end if

  end subroutine mozart_mechanism_create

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

  logical function chem_mechanism_is_active()
    chem_mechanism_is_active = .false.
    if( allocated( mech ) ) then
       chem_mechanism_is_active = len_trim( mech%name ) > 0
    end if
  end function chem_mechanism_is_active

  ! Dispatch solver lifecycle hooks on the protected `mech` instance.
  subroutine chem_mechanism_solver_init( ncol, nlev, errmsg, errflg )
    integer,          intent(in)  :: ncol, nlev
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0
    if( .not. chem_mechanism_is_active() ) return
    call mech%solver_init( ncol, nlev, errmsg, errflg )
  end subroutine chem_mechanism_solver_init

  subroutine chem_mechanism_solver_run( ncol, nlev, dt, temp, pmid, invariants, &
                                        rate, extfrc, vmr, prod_out, loss_out, &
                                        nfail_step, nfail_cell, errmsg, errflg )
    integer,          intent(in)    :: ncol, nlev
    real(kind_phys),  intent(in)    :: dt
    real(kind_phys),  intent(in)    :: temp(:,:)
    real(kind_phys),  intent(in)    :: pmid(:,:)
    real(kind_phys),  intent(in)    :: invariants(:,:,:)
    real(kind_phys),  intent(in)    :: rate(:,:,:)
    real(kind_phys),  intent(in)    :: extfrc(:,:,:)
    real(kind_phys),  intent(inout) :: vmr(:,:,:)
    real(kind_phys),  intent(out)   :: prod_out(:,:,:)
    real(kind_phys),  intent(out)   :: loss_out(:,:,:)
    integer,          intent(out)   :: nfail_step, nfail_cell
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    nfail_step = 0
    nfail_cell = 0
    errmsg = ''
    errflg = 0
    if( .not. chem_mechanism_is_active() ) return
    call mech%solver_run( ncol, nlev, dt, temp, pmid, invariants, rate, extfrc, &
                          vmr, prod_out, loss_out, nfail_step, nfail_cell, errmsg, errflg )
  end subroutine chem_mechanism_solver_run

  subroutine chem_mechanism_solver_final( errmsg, errflg )
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0
    if( .not. allocated( mech ) ) return
    call mech%solver_final( errmsg, errflg )
  end subroutine chem_mechanism_solver_final

  ! Release the active mechanism (final phase and unit tests activating several in turn)
  subroutine chem_mechanism_reset()
    if( allocated( mech ) ) deallocate( mech )
  end subroutine chem_mechanism_reset

  logical function is_water( name )
    character(len=*), intent(in) :: name
    is_water = trim( name ) == 'H2O'
  end function is_water

  logical function is_number( name )
    character(len=*), intent(in) :: name
    is_number = name(1:min(5, len(name))) == 'num_a'
  end function is_number

  !--------------------------------------------------------------------
  ! Default base-class stubs (overridden by backends that need them)
  !--------------------------------------------------------------------

  subroutine chem_mech_setrxt_stub( this, ncol, nlev, nrxt, rate, temp, m )
    class(chem_mechanism_t), intent(in)    :: this
    integer,                 intent(in)    :: ncol, nlev, nrxt
    real(kind_phys),         intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),         intent(in)    :: temp(ncol,nlev)
    real(kind_phys),         intent(in)    :: m(ncol,nlev)
  end subroutine chem_mech_setrxt_stub

  subroutine chem_mech_setrxt_hrates_stub( this, ncol, nlev, nrxt, kbot, rate, temp, m )
    class(chem_mechanism_t), intent(in)    :: this
    integer,                 intent(in)    :: ncol, nlev, nrxt, kbot
    real(kind_phys),         intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),         intent(in)    :: temp(ncol,nlev)
    real(kind_phys),         intent(in)    :: m(ncol,nlev)
  end subroutine chem_mech_setrxt_hrates_stub

  subroutine chem_mech_adjrxt_stub( this, ncol, nlev, nrxt, ninv, rate, inv, m )
    class(chem_mechanism_t), intent(in)    :: this
    integer,                 intent(in)    :: ncol, nlev, nrxt, ninv
    real(kind_phys),         intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),         intent(in)    :: inv(ncol,nlev,ninv)
    real(kind_phys),         intent(in)    :: m(ncol,nlev)
  end subroutine chem_mech_adjrxt_stub

  subroutine chem_mech_phtadj_stub( this, ncol, nlev, nphot, ninv, p_rate, inv, m )
    class(chem_mechanism_t), intent(in)    :: this
    integer,                 intent(in)    :: ncol, nlev, nphot, ninv
    real(kind_phys),         intent(inout) :: p_rate(ncol,nlev,nphot)
    real(kind_phys),         intent(in)    :: inv(ncol,nlev,ninv)
    real(kind_phys),         intent(in)    :: m(ncol,nlev)
  end subroutine chem_mech_phtadj_stub

  subroutine chem_mech_set_rates_stub( this, ncol, nlev, nrxt, nspc, rxt_rates, sol )
    class(chem_mechanism_t), intent(in)    :: this
    integer,                 intent(in)    :: ncol, nlev, nrxt, nspc
    real(kind_phys),         intent(inout) :: rxt_rates(ncol,nlev,nrxt)
    real(kind_phys),         intent(in)    :: sol(ncol,nlev,nspc)
  end subroutine chem_mech_set_rates_stub

  subroutine chem_mech_solver_init_stub( this, ncol, nlev, errmsg, errflg )
    class(chem_mechanism_t), intent(inout) :: this
    integer,                 intent(in)    :: ncol, nlev
    character(len=*),        intent(out)   :: errmsg
    integer,                 intent(out)   :: errflg
    errmsg = ''
    errflg = 0
  end subroutine chem_mech_solver_init_stub

  subroutine chem_mech_solver_final_stub( this, errmsg, errflg )
    class(chem_mechanism_t), intent(inout) :: this
    character(len=*),        intent(out)   :: errmsg
    integer,                 intent(out)   :: errflg
    errmsg = ''
    errflg = 0
  end subroutine chem_mech_solver_final_stub

  !--------------------------------------------------------------------
  ! MOZART / chem_proc backend overrides
  !--------------------------------------------------------------------

  subroutine mozart_mech_setrxt( this, ncol, nlev, nrxt, rate, temp, m )
    class(mozart_mechanism_t), intent(in)    :: this
    integer,                   intent(in)    :: ncol, nlev, nrxt
    real(kind_phys),           intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),           intent(in)    :: temp(ncol,nlev)
    real(kind_phys),           intent(in)    :: m(ncol,nlev)
    if( associated( this%setrxt_fn ) ) then
       call this%setrxt_fn( ncol, nlev, nrxt, rate, temp, m )
    end if
  end subroutine mozart_mech_setrxt

  subroutine mozart_mech_setrxt_hrates( this, ncol, nlev, nrxt, kbot, rate, temp, m )
    class(mozart_mechanism_t), intent(in)    :: this
    integer,                   intent(in)    :: ncol, nlev, nrxt, kbot
    real(kind_phys),           intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),           intent(in)    :: temp(ncol,nlev)
    real(kind_phys),           intent(in)    :: m(ncol,nlev)
    if( associated( this%setrxt_hrates_fn ) ) then
       call this%setrxt_hrates_fn( ncol, nlev, nrxt, kbot, rate, temp, m )
    end if
  end subroutine mozart_mech_setrxt_hrates

  subroutine mozart_mech_adjrxt( this, ncol, nlev, nrxt, ninv, rate, inv, m )
    class(mozart_mechanism_t), intent(in)    :: this
    integer,                   intent(in)    :: ncol, nlev, nrxt, ninv
    real(kind_phys),           intent(inout) :: rate(ncol,nlev,nrxt)
    real(kind_phys),           intent(in)    :: inv(ncol,nlev,ninv)
    real(kind_phys),           intent(in)    :: m(ncol,nlev)
    if( associated( this%adjrxt_fn ) ) then
       call this%adjrxt_fn( ncol, nlev, nrxt, ninv, rate, inv, m )
    end if
  end subroutine mozart_mech_adjrxt

  subroutine mozart_mech_phtadj( this, ncol, nlev, nphot, ninv, p_rate, inv, m )
    class(mozart_mechanism_t), intent(in)    :: this
    integer,                   intent(in)    :: ncol, nlev, nphot, ninv
    real(kind_phys),           intent(inout) :: p_rate(ncol,nlev,nphot)
    real(kind_phys),           intent(in)    :: inv(ncol,nlev,ninv)
    real(kind_phys),           intent(in)    :: m(ncol,nlev)
    if( associated( this%phtadj_fn ) ) then
       call this%phtadj_fn( ncol, nlev, nphot, ninv, p_rate, inv, m )
    end if
  end subroutine mozart_mech_phtadj

  subroutine mozart_mech_set_rates( this, ncol, nlev, nrxt, nspc, rxt_rates, sol )
    class(mozart_mechanism_t), intent(in)    :: this
    integer,                   intent(in)    :: ncol, nlev, nrxt, nspc
    real(kind_phys),           intent(inout) :: rxt_rates(ncol,nlev,nrxt)
    real(kind_phys),           intent(in)    :: sol(ncol,nlev,nspc)
    if( associated( this%set_rates_fn ) ) then
       call this%set_rates_fn( ncol, nlev, nrxt, nspc, rxt_rates, sol )
    end if
  end subroutine mozart_mech_set_rates

  subroutine mozart_mech_solver_init( this, ncol, nlev, errmsg, errflg )
    class(mozart_mechanism_t), intent(inout) :: this
    integer,                   intent(in)    :: ncol, nlev
    character(len=*),          intent(out)   :: errmsg
    integer,                   intent(out)   :: errflg
    errmsg = ''
    errflg = 0
    if( associated( this%imp_slv_inti_fn ) ) then
       call this%imp_slv_inti_fn()
    end if
  end subroutine mozart_mech_solver_init

  ! Advance MOZART explicit-class (forward Euler) then implicit-class (Newton-Raphson) species.
  ! In-solver washout (het_rates) is zero because NEU wet deposition runs as a separate scheme;
  ! explicit solver runs over all levels (ltrop = 0).
  subroutine mozart_mech_solver_run( this, ncol, nlev, dt, temp, pmid, invariants, &
                                     rate, extfrc, vmr, prod_out, loss_out, &
                                     nfail_step, nfail_cell, errmsg, errflg )
    class(mozart_mechanism_t), intent(inout) :: this
    integer,                   intent(in)    :: ncol, nlev
    real(kind_phys),           intent(in)    :: dt
    real(kind_phys),           intent(in)    :: temp(:,:)
    real(kind_phys),           intent(in)    :: pmid(:,:)
    real(kind_phys),           intent(in)    :: invariants(:,:,:)
    real(kind_phys),           intent(in)    :: rate(:,:,:)
    real(kind_phys),           intent(in)    :: extfrc(:,:,:)
    real(kind_phys),           intent(inout) :: vmr(:,:,:)
    real(kind_phys),           intent(out)   :: prod_out(:,:,:)
    real(kind_phys),           intent(out)   :: loss_out(:,:,:)
    integer,                   intent(out)   :: nfail_step, nfail_cell
    character(len=*),          intent(out)   :: errmsg
    integer,                   intent(out)   :: errflg

    real(kind_phys), allocatable :: het_rates(:,:,:)
    real(kind_phys), allocatable :: extfrc_loc(:,:,:)
    real(kind_phys), allocatable :: prod_loc(:,:,:)
    real(kind_phys), allocatable :: loss_loc(:,:,:)
    real(kind_phys), allocatable :: prod_exp(:,:,:)
    real(kind_phys), allocatable :: loss_exp(:,:,:)
    integer :: ltrop(ncol)
    integer :: nextfrc, ncls, nclsexp

    nfail_step = 0
    nfail_cell = 0
    errmsg = ''
    errflg = 0

    nextfrc = max( 1, this%nextfrc )
    ncls    = max( 1, this%nimplicit )
    nclsexp = max( 1, this%nexplicit )
    allocate( het_rates(ncol,nlev,this%nspecies), extfrc_loc(ncol,nlev,nextfrc), &
              prod_loc(ncol,nlev,ncls), loss_loc(ncol,nlev,ncls), &
              prod_exp(ncol,nlev,nclsexp), loss_exp(ncol,nlev,nclsexp), &
              stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = 'mozart_mech_solver_run: allocation failed: ' // trim( errmsg )
       return
    end if
    het_rates(:,:,:) = 0._kind_phys
    extfrc_loc(:,:,:) = 0._kind_phys
    if( this%nextfrc > 0 ) extfrc_loc(:,:,:) = extfrc(:ncol,:,:)
    ltrop(:) = 0

    if( associated( this%exp_sol_fn ) ) then
       call this%exp_sol_fn( ncol, nlev, this%nspecies, this%nrxt, nextfrc, nclsexp, vmr, rate, &
                             het_rates, extfrc_loc, dt, ltrop, prod_exp, loss_exp )
    end if

    if( associated( this%imp_sol_fn ) ) then
       call this%imp_sol_fn( ncol, nlev, this%nspecies, this%nrxt, nextfrc, ncls, vmr, rate, &
                             het_rates, extfrc_loc, dt, prod_loc, loss_loc, nfail_step, nfail_cell )
    end if

    if( this%nimplicit > 0 ) then
       prod_out(:ncol,:,:) = prod_loc(:,:,:)
       loss_out(:ncol,:,:) = loss_loc(:,:,:)
    end if

    deallocate( het_rates, extfrc_loc, prod_loc, loss_loc, prod_exp, loss_exp )

  end subroutine mozart_mech_solver_run

  !--------------------------------------------------------------------
  ! Name lookups (return 1-based index, or 0 if absent).
  !--------------------------------------------------------------------

  integer function chem_mech_spc_ndx( this, spc_name, ignore_case ) result( ndx )
    use atmos_phys_string_utils, only: to_upper
    class(chem_mechanism_t), intent(in) :: this
    character(len=*),        intent(in) :: spc_name
    logical, optional,       intent(in) :: ignore_case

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

  integer function chem_mech_inv_ndx( this, inv_name ) result( ndx )
    class(chem_mechanism_t), intent(in) :: this
    character(len=*),        intent(in) :: inv_name
    integer :: m
    ndx = 0
    do m = 1, this%ninv
       if( trim( inv_name ) == trim( this%invariants(m) ) ) then
          ndx = m
          exit
       end if
    end do
  end function chem_mech_inv_ndx

  integer function chem_mech_extfrc_ndx( this, frc_name ) result( ndx )
    class(chem_mechanism_t), intent(in) :: this
    character(len=*),        intent(in) :: frc_name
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
  integer function chem_mech_rxt_ndx( this, tag ) result( ndx )
    class(chem_mechanism_t), intent(in) :: this
    character(len=*),        intent(in) :: tag
    integer :: m
    ndx = 0
    do m = 1, this%nrxt_tag
       if( trim( tag ) == trim( this%rxt_tag(m) ) ) then
          ndx = this%rxt_tag_map(m)
          exit
       end if
    end do
  end function chem_mech_rxt_ndx

  logical function chem_mech_is_short_lived( this, spc_name ) result( slvd )
    class(chem_mechanism_t), intent(in) :: this
    character(len=*),        intent(in) :: spc_name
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
