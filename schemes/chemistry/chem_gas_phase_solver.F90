module chem_gas_phase_solver
!---------------------------------------------------------------------
! The gas-phase mechanism solver and the schemes that stage and
! unstage its mechanism-ordered species array, laid out in SDF run
! order. Together they are the mechanism-side boundary of CAM's
! gas_phase_chemdr: the constituent-ordered chemistry vmr workspace
! (chem_vmr_workspace) stays mechanism-agnostic, while everything in
! this file depends on the active mechanism and its species map and
! is gated on chem_mechanism_is_active.
!
!   chem_h2o_vmr      h2ovmr = mbar * q / M(H2O)        <-- this file
!       |
!   chem_vmr_gather   workspace -> mechanism order      <-- this file
!       |
!       |  (separate scheme files run here: chem_ccmi_tracers,
!       |   chem_setinv, the surface-area/SAD chain, rate constants,
!       |   het rates, usrrxt, photolysis, chem_extfrc)
!       v
!   chem_gas_phase_solver   explicit + implicit solve   <-- this file
!       |
!       |  (chem_prod_loss_diagnostics, chem_o3s_reset,
!       |   chem_nat_settling)
!       v
!   chem_vmr_scatter  mechanism order -> workspace;     <-- this file
!       |             H2O tendency formed here
!       |
!       |  (the MAM microphysics cluster runs here)
!       v
!   chem_negtrc       zero negative solved slots        <-- this file
!       |
!       v
!   (chem_fixed_lower_bc, chem_vmr_unpack, apply_constituent_tendencies)
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_h2o_vmr_init
  public :: chem_h2o_vmr_run
  public :: chem_vmr_gather_run
  public :: chem_gas_phase_solver_init
  public :: chem_gas_phase_solver_run
  public :: chem_vmr_scatter_run
  public :: chem_negtrc_run

  ! H2O molar mass for chem_h2o_vmr [g mol-1]: the mechanism's solution-species
  ! adv_mass, else its invariant fix_mass, else 18 as CAM's init_mass_xforms.
  real(kind_phys) :: mw_h2o = 18.0_kind_phys

  ! Mechanism index of H2SO4 for the solver's del_h2so4_gasprod bracket.
  integer :: h2so4_ndx = 0

contains

  !-------------------------------------------------------------------
  ! Water vapor molar mixing ratio for the gas-phase chemistry chain:
  ! vmr = mbar * q / M(H2O), CAM's mmr2vmr expression with the molar
  ! mass the mechanism carries for H2O. One producer, so the
  ! invariants, the user rates and the solver all see the number CAM's
  ! driver passes them.
  !-------------------------------------------------------------------
!> \section arg_table_chem_h2o_vmr_init Argument Table
!! \htmlinclude chem_h2o_vmr_init.html
  subroutine chem_h2o_vmr_init( errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: ndx

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    ndx = mech%spc_ndx( 'H2O' )
    if( ndx > 0 ) then
       mw_h2o = mech%adv_mass(ndx)
       return
    end if
    ndx = mech%inv_ndx( 'H2O' )
    if( ndx > 0 ) then
       mw_h2o = mech%fix_mass(ndx)
    end if

  end subroutine chem_h2o_vmr_init

!> \section arg_table_chem_h2o_vmr_run Argument Table
!! \htmlinclude chem_h2o_vmr_run.html
  subroutine chem_h2o_vmr_run( ncol, q, mbar, h2ovmr, errmsg, errflg )
    use chem_mechanism_mod, only: chem_mechanism_is_active

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: q(:,:)        ! water vapor mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)  :: mbar(:,:)     ! mean wet air mass [g mol-1]
    real(kind_phys),  intent(out) :: h2ovmr(:,:)   ! [mol mol-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) then
       h2ovmr(:,:) = 0.0_kind_phys
       return
    end if

    h2ovmr(:ncol,:) = mbar(:ncol,:) * q(:ncol,:) / mw_h2o

  end subroutine chem_h2o_vmr_run

  !-------------------------------------------------------------------
  ! Gather the mechanism-ordered species array from the constituent-
  ! ordered chemistry vmr workspace through the species map (CAM's
  ! map2chm scan). H2O comes from the water vapor vmr; it has no
  ! workspace slot because the host water vapor is a water species.
  !-------------------------------------------------------------------
!> \section arg_table_chem_vmr_gather_run Argument Table
!! \htmlinclude chem_vmr_gather_run.html
  subroutine chem_vmr_gather_run( ncol, h2ovmr, vmr_ws, vmr, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active
    use chem_species_map,   only: chem_spc_cnst_ndx, chem_h2o_spc_ndx

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: h2ovmr(:,:)     ! [mol mol-1]
    real(kind_phys),  intent(in)  :: vmr_ws(:,:,:)   ! workspace, constituent order
    real(kind_phys),  intent(out) :: vmr(:,:,:)      ! mechanism order [mol mol-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: m

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    do m = 1, mech%nspecies
       if( m == chem_h2o_spc_ndx ) then
          vmr(:ncol,:,m) = h2ovmr(:ncol,:)
       else
          vmr(:ncol,:,m) = vmr_ws(:ncol,:,chem_spc_cnst_ndx(m))
       end if
    end do

  end subroutine chem_vmr_gather_run

  !-------------------------------------------------------------------
  ! Advance the mechanism-ordered species one physics step with the
  ! active mechanism's generated solvers, as CAM's gas_phase_chemdr
  ! does: the explicit (forward Euler) class first, then the implicit
  ! class (Newton-Raphson backward Euler). Washout rates are zero
  ! because the default NEU wet deposition is a separate tendency
  ! scheme, and the explicit solver is applied at every level as CAM
  ! does (ltrop = 0).
  !
  ! Outputs the implicit-class production and loss (vmr s-1, in the
  ! solver's permuted class order) for the diagnostics and the H2SO4
  ! change for MAM nucleation. Non-convergence is counted, not fatal:
  ! CAM logs it and carries on.
  !-------------------------------------------------------------------
!> \section arg_table_chem_gas_phase_solver_init Argument Table
!! \htmlinclude chem_gas_phase_solver_init.html
  subroutine chem_gas_phase_solver_init( amIRoot, iulog, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    ! solver tolerances per species class
    call mech%imp_slv_inti()

    h2so4_ndx = mech%spc_ndx( 'H2SO4' )

    if( amIRoot ) then
       write(iulog,'(a,i0,a,i0,a)') 'chem_gas_phase_solver: mechanism ' // trim( mech%name ) // ', ', &
            mech%nexplicit, ' explicit and ', mech%nimplicit, ' implicit species'
    end if

  end subroutine chem_gas_phase_solver_init

!> \section arg_table_chem_gas_phase_solver_run Argument Table
!! \htmlinclude chem_gas_phase_solver_run.html
  subroutine chem_gas_phase_solver_run( ncol, pver, dt, amIRoot, iulog, rate, extfrc, &
                                        vmr, prod_out, loss_out, del_h2so4_gasprod, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: dt                      ! [s]
    logical,          intent(in)    :: amIRoot
    integer,          intent(in)    :: iulog
    real(kind_phys),  intent(in)    :: rate(:,:,:)             ! adjusted rate constants
    real(kind_phys),  intent(in)    :: extfrc(:,:,:)           ! external forcing [mol mol-1 s-1]
    real(kind_phys),  intent(inout) :: vmr(:,:,:)              ! mechanism order [mol mol-1]
    real(kind_phys),  intent(out)   :: prod_out(:,:,:)         ! implicit-class production [mol mol-1 s-1]
    real(kind_phys),  intent(out)   :: loss_out(:,:,:)         ! implicit-class loss [mol mol-1 s-1]
    real(kind_phys),  intent(out)   :: del_h2so4_gasprod(:,:)  ! H2SO4 change this step [mol mol-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    ! the kernels dimension their work arrays with max(1, n), as CAM's driver does
    real(kind_phys), allocatable :: het_rates(:,:,:)
    real(kind_phys), allocatable :: extfrc_loc(:,:,:)
    real(kind_phys), allocatable :: prod_loc(:,:,:)
    real(kind_phys), allocatable :: loss_loc(:,:,:)
    real(kind_phys), allocatable :: prod_exp(:,:,:)
    real(kind_phys), allocatable :: loss_exp(:,:,:)
    integer :: ltrop(ncol)
    integer :: nextfrc, ncls, nclsexp
    integer :: nfail_step, nfail_cell

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) then
       del_h2so4_gasprod(:,:) = 0._kind_phys
       return
    end if

    nextfrc = max( 1, mech%nextfrc )
    ncls    = max( 1, mech%nimplicit )
    nclsexp = max( 1, mech%nexplicit )
    allocate( het_rates(ncol,pver,mech%nspecies), extfrc_loc(ncol,pver,nextfrc), &
              prod_loc(ncol,pver,ncls), loss_loc(ncol,pver,ncls), &
              prod_exp(ncol,pver,nclsexp), loss_exp(ncol,pver,nclsexp), stat=errflg )
    if( errflg /= 0 ) then
       errmsg = 'chem_gas_phase_solver_run: allocation failed'
       return
    end if
    het_rates(:,:,:) = 0._kind_phys
    extfrc_loc(:,:,:) = 0._kind_phys
    if( mech%nextfrc > 0 ) extfrc_loc(:,:,:) = extfrc(:ncol,:,:)
    ltrop(:) = 0

    ! H2SO4 before gas-phase chemistry, for the later new particle nucleation
    if( h2so4_ndx > 0 ) then
       del_h2so4_gasprod(:ncol,:) = vmr(:ncol,:,h2so4_ndx)
    else
       del_h2so4_gasprod(:,:) = 0._kind_phys
    end if

    ! The explicit solver's prod/loss belong to the explicit class, whose
    ! size is independent of the implicit class the diagnostics read, so it
    ! gets its own buffers. CAM registers <species>_CHMP/_CHML for the
    ! explicit class inside its exp_sol; that output is not ported yet.
    call mech%exp_sol( ncol, pver, mech%nspecies, mech%nrxt, nextfrc, nclsexp, vmr, rate, &
                       het_rates, extfrc_loc, dt, ltrop, prod_exp, loss_exp )

    call mech%imp_sol( ncol, pver, mech%nspecies, mech%nrxt, nextfrc, ncls, vmr, rate, &
                       het_rates, extfrc_loc, dt, prod_loc, loss_loc, nfail_step, nfail_cell )

    if( mech%nimplicit > 0 ) then
       prod_out(:ncol,:,:) = prod_loc(:,:,:)
       loss_out(:ncol,:,:) = loss_loc(:,:,:)
    end if

    if( h2so4_ndx > 0 ) then
       del_h2so4_gasprod(:ncol,:) = vmr(:ncol,:,h2so4_ndx) - del_h2so4_gasprod(:ncol,:)
    end if

    if( amIRoot .and. ( nfail_step > 0 .or. nfail_cell > 0 ) ) then
       write(iulog,'(a,i0,a,i0,a)') 'chem_gas_phase_solver: implicit solver cut the step ', &
            nfail_step, ' times; ', nfail_cell, ' cells did not converge'
    end if

    deallocate( het_rates, extfrc_loc, prod_loc, loss_loc, prod_exp, loss_exp )

  end subroutine chem_gas_phase_solver_run

  !-------------------------------------------------------------------
  ! Scatter the solved mechanism-ordered species back into the
  ! constituent-ordered chemistry vmr workspace, whose later difference
  ! unpack (chem_vmr_unpack) forms the constituent tendencies as CAM's
  ! vmr2mmr does at the end of its driver.
  !
  ! H2O has no workspace slot: its tendency is formed here, as CAM
  ! forms it, (adv_mass * vmr / mbar - q) * (1/dt), and accumulated
  ! into the constituent tendency of the host water vapor. CAM's
  ! negtrc zeroes a negative H2O vmr before that conversion; the
  ! aerosol cluster between the solver and negtrc never touches H2O,
  ! so the reset is applied here. CAM skips the water vapor tendency
  ! under chem_rad_passive; that option is not exposed yet.
  !-------------------------------------------------------------------
!> \section arg_table_chem_vmr_scatter_run Argument Table
!! \htmlinclude chem_vmr_scatter_run.html
  subroutine chem_vmr_scatter_run( ncol, dt, q, mbar, vmr, vmr_ws, const_tend, errmsg, errflg )
    use chem_mechanism_mod, only: mech, chem_mechanism_is_active
    use chem_species_map,   only: chem_spc_cnst_ndx, chem_h2o_spc_ndx

    integer,          intent(in)    :: ncol
    real(kind_phys),  intent(in)    :: dt                 ! [s]
    real(kind_phys),  intent(in)    :: q(:,:)             ! water vapor mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)    :: mbar(:,:)          ! mean wet air mass [g mol-1]
    real(kind_phys),  intent(in)    :: vmr(:,:,:)         ! mechanism order [mol mol-1]
    real(kind_phys),  intent(inout) :: vmr_ws(:,:,:)      ! workspace, constituent order
    real(kind_phys),  intent(inout) :: const_tend(:,:,:)  ! [kg kg-1 s-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    real(kind_phys) :: h2o(ncol,size(q,2))
    real(kind_phys) :: delt_inverse
    integer :: m, qidx

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    do m = 1, mech%nspecies
       if( m == chem_h2o_spc_ndx ) cycle
       vmr_ws(:ncol,:,chem_spc_cnst_ndx(m)) = vmr(:ncol,:,m)
    end do

    if( chem_h2o_spc_ndx > 0 ) then
       qidx = chem_spc_cnst_ndx(chem_h2o_spc_ndx)
       h2o(:,:) = vmr(:ncol,:,chem_h2o_spc_ndx)
       where( h2o(:,:) < 0._kind_phys )
          h2o(:,:) = 0._kind_phys
       end where
       delt_inverse = 1._kind_phys / dt
       const_tend(:ncol,:,qidx) = const_tend(:ncol,:,qidx) + &
            (mech%adv_mass(chem_h2o_spc_ndx) * h2o(:,:) / mbar(:ncol,:) - q(:ncol,:)) * delt_inverse
    end if

  end subroutine chem_vmr_scatter_run

  !-------------------------------------------------------------------
  ! Reset negative mixing ratios to zero in the solved slots of the
  ! chemistry vmr workspace (CAM's negtrc, called after the aerosol
  ! cluster and before the tendencies are formed). H2O is reset by
  ! chem_vmr_scatter, where its tendency is formed.
  !-------------------------------------------------------------------
!> \section arg_table_chem_negtrc_run Argument Table
!! \htmlinclude chem_negtrc_run.html
  subroutine chem_negtrc_run( ncol, num_q, vmr_slot_kind, vmr_ws, errmsg, errflg )
    use chem_vmr_workspace, only: CHEM_VMR_SLOT_SOLVED
    use chem_mechanism_mod, only: chem_mechanism_is_active

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: num_q
    integer,          intent(in)    :: vmr_slot_kind(:) ! (num_q) workspace role
    real(kind_phys),  intent(inout) :: vmr_ws(:,:,:)   ! workspace, constituent order
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: m, nneg

    errmsg = ''
    errflg = 0

    if( .not. chem_mechanism_is_active() ) return

    do m = 1, num_q
       if( vmr_slot_kind(m) /= CHEM_VMR_SLOT_SOLVED ) cycle
       nneg = count( vmr_ws(:ncol,:,m) < 0._kind_phys )
       if( nneg > 0 ) then
          where( vmr_ws(:ncol,:,m) < 0._kind_phys )
             vmr_ws(:ncol,:,m) = 0._kind_phys
          end where
       end if
    end do

  end subroutine chem_negtrc_run

end module chem_gas_phase_solver
