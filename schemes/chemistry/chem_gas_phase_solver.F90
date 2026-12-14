module chem_gas_phase_solver
!---------------------------------------------------------------------
! Gas-phase chemistry solver and its mechanism-order staging schemes,
! laid out in suite run order. All schemes here depend on the active
! mechanism descriptor and idle when no mechanism is active:
!
!   chem_h2o_vmr            - water vapor VMR = mbar * q / M(H2O)
!   chem_vmr_gather         - workspace (constituent order) -> mechanism order
!   chem_gas_phase_solver   - explicit (forward Euler) + implicit (Newton-Raphson)
!   chem_vmr_scatter        - mechanism order -> workspace; accumulates H2O tendency
!   chem_negtrc             - zero negative solved VMR slots after aerosol cluster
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

  ! H2O molar mass [g mol-1]: mechanism solution species, else invariant, else 18.
  real(kind_phys) :: mw_h2o = 18.0_kind_phys

  ! Mechanism index of H2SO4 for del_h2so4_gasprod.
  integer :: h2so4_ndx = 0

contains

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

  ! Gather mechanism-ordered VMR from the constituent-ordered workspace.
  ! H2O has no workspace slot and is read from h2ovmr.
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

  ! Advance mechanism-ordered species by dt (explicit class, then implicit class).
  ! In-solver washout (het_rates) is zero because NEU wet deposition runs as a
  ! separate scheme; explicit solver runs over all levels (ltrop = 0).
  ! Outputs implicit-class prod/loss in solver class order and del_h2so4_gasprod.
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

    if( mech%nimplicit > 0 ) then
       call mech%imp_slv_inti_fn()
    end if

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

    real(kind_phys), allocatable :: het_rates(:,:,:)
    real(kind_phys), allocatable :: extfrc_loc(:,:,:)
    real(kind_phys), allocatable :: prod_loc(:,:,:)
    real(kind_phys), allocatable :: loss_loc(:,:,:)
    real(kind_phys), allocatable :: prod_exp(:,:,:)
    real(kind_phys), allocatable :: loss_exp(:,:,:)
    integer :: ltrop(ncol)
    integer :: nextfrc, ncls, nclsexp
    integer :: nfail_step, nfail_cell

    nfail_step = 0
    nfail_cell = 0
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
              stat=errflg, errmsg=errmsg )
    if( errflg /= 0 ) then
       errmsg = 'chem_gas_phase_solver_run: allocation failed: ' // trim( errmsg )
       return
    end if
    het_rates(:,:,:)  = 0._kind_phys
    extfrc_loc(:,:,:) = 0._kind_phys
    if( mech%nextfrc > 0 ) extfrc_loc(:,:,:) = extfrc(:ncol,:,:)

    ! H2SO4 before gas-phase chemistry, for the later new particle nucleation
    if( h2so4_ndx > 0 ) then
       del_h2so4_gasprod(:ncol,:) = vmr(:ncol,:,h2so4_ndx)
    else
       del_h2so4_gasprod(:,:) = 0._kind_phys
    end if

    if( mech%nexplicit > 0 ) then
       allocate( prod_exp(ncol,pver,nclsexp), loss_exp(ncol,pver,nclsexp), &
                 stat=errflg, errmsg=errmsg )
       if( errflg /= 0 ) then
          errmsg = 'chem_gas_phase_solver_run: explicit scratch allocation failed: ' // trim( errmsg )
          return
       end if
       ltrop(:) = 0
       call mech%exp_sol_fn( ncol, pver, mech%nspecies, mech%nrxt, nextfrc, nclsexp, vmr, rate, &
                             het_rates, extfrc_loc, dt, ltrop, prod_exp, loss_exp )
       deallocate( prod_exp, loss_exp )
    end if

    if( mech%nimplicit > 0 ) then
       allocate( prod_loc(ncol,pver,ncls), loss_loc(ncol,pver,ncls), &
                 stat=errflg, errmsg=errmsg )
       if( errflg /= 0 ) then
          errmsg = 'chem_gas_phase_solver_run: implicit scratch allocation failed: ' // trim( errmsg )
          return
       end if
       call mech%imp_sol_fn( ncol, pver, mech%nspecies, mech%nrxt, nextfrc, ncls, vmr, rate, &
                             het_rates, extfrc_loc, dt, prod_loc, loss_loc, nfail_step, nfail_cell )
       prod_out(:ncol,:,:) = prod_loc(:,:,:)
       loss_out(:ncol,:,:) = loss_loc(:,:,:)
       deallocate( prod_loc, loss_loc )
    end if

    deallocate( het_rates, extfrc_loc )

    if( h2so4_ndx > 0 ) then
       del_h2so4_gasprod(:ncol,:) = vmr(:ncol,:,h2so4_ndx) - del_h2so4_gasprod(:ncol,:)
    end if

    if( amIRoot .and. ( nfail_step > 0 .or. nfail_cell > 0 ) ) then
       write(iulog,'(a,i0,a,i0,a)') 'chem_gas_phase_solver: implicit solver cut the step ', &
            nfail_step, ' times; ', nfail_cell, ' cells did not converge'
    end if

  end subroutine chem_gas_phase_solver_run

  ! Scatter solved species back into the constituent-ordered VMR workspace.
  ! H2O has no workspace slot, so negative values are zeroed and its MMR
  ! tendency is accumulated directly into const_tend here.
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

  ! Zero negative mixing ratios in solved workspace slots after the aerosol cluster.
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
