! Production interstitials of the MAM microphysics VMR cluster: the CCPP
! decomposition of the inline glue of CAM's aero_model_gasaerexch driver
! (modal_aero/aero_model.F90), which wraps setsox, gasaerexch, rename,
! newnuc and coag. The schemes appear below in SDF run order:
!
!   mam_vmr_checkpoint_presetsox  <-- this file
!       |
!   modal_aero_setsox_ccpp (mutates vmr in place)
!       |
!   mam_setsox_tendency           <-- this file
!       |    setsox_vmr_tend = (vmr - vmr_presetsox)/dt, rename's dqdt_other
!   modal_aero_gasaerexch_ccpp (writes dqdt, dotend)
!       |
!   modal_aero_rename_ccpp (accumulates onto dqdt)
!       |
!   mam_vmr_apply                 <-- this file
!       |    vmr += dqdt*dt where dotend; brackets del_h2so4_aeruptk
!   modal_aero_newnuc_ccpp (consumes del_h2so4_gasprod and _aeruptk)
!       |
!   modal_aero_coag_ccpp
!       |
!   mam_nh4_from_nh3              <-- this file
!            NH3 consumed since the pre-setsox checkpoint -> NH4
!
! The test-only counterparts (snapshot inject and the post-newnuc/post-coag
! comparison checkpoints) live in mam_vmr_snapshot_checkpoints; this file is
! part of the production chain.
module modal_aero_gasaerexch_interstitials
  use ccpp_kinds, only: kind_phys
  implicit none
  private

  public :: mam_vmr_checkpoint_presetsox_run
  public :: mam_setsox_tendency_run
  public :: mam_vmr_apply_init
  public :: mam_vmr_apply_run
  public :: mam_nh4_from_nh3_init
  public :: mam_nh4_from_nh3_run

  ! H2SO4 constituent index (0 when absent), resolved by mam_vmr_apply_init.
  integer :: idx_h2so4 = 0

  ! Packed-vmr slots of the NH3 and NH4 solution species, resolved by
  ! mam_nh4_from_nh3_init (negative when the species is absent or prescribed).
  integer :: idx_nh3 = -1
  integer :: idx_nh4 = -1

contains

  ! Observe-only checkpoint: copy the working MAM microphysics vmr array into
  ! the pre-setsox checkpoint variable.
  !
  ! Placed immediately before setsox. mam_setsox_tendency differences the
  ! post-setsox vmr against this copy to recover CAM's aqueous-chemistry-only
  ! tendency, which renaming consumes as its "prior process" growth. The
  ! cluster-entry checkpoint cannot serve that purpose in the production chain:
  ! it is taken at pack time, before the gas-phase solver, and the solver
  ! changes aerosol species too (SOA photolysis, external forcing), so a
  ! difference against it would count those changes as aqueous growth.
  ! mam_nh4_from_nh3 also reads this copy at the cluster exit as the NH3 at
  ! cluster entry (CAM's nh3_beg, saved at the same point), so the checkpoint
  ! must stay unmodified through the cluster.
  ! The working vmr is not modified.
!> \section arg_table_mam_vmr_checkpoint_presetsox_run Argument Table
!! \htmlinclude mam_vmr_checkpoint_presetsox_run.html
  subroutine mam_vmr_checkpoint_presetsox_run(ncol, vmr, vmr_presetsox, &
                                              errmsg, errflg)
    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: vmr(:,:,:)            ! (ncol,pver,num_q) working molar mixing ratio
    real(kind_phys),  intent(out) :: vmr_presetsox(:,:,:)  ! (ncol,pver,num_q) pre-setsox checkpoint copy
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    vmr_presetsox(:ncol,:,:) = vmr(:ncol,:,:)

  end subroutine mam_vmr_checkpoint_presetsox_run

  ! Recover the aqueous sulfur chemistry (setsox) tendency as a stored
  ! difference against the pre-setsox checkpoint:
  !
  !     mam_setsox_vmr_tend = (vmr - vmr_presetsox) / deltat
  !
  ! This reproduces CAM's dvmrdt/dvmrcwdt computation at the aero_model setsox
  ! call site (vmr saved immediately before setsox, differenced after), which
  ! rename later consumes as its dqdt_other/dqqcwdt_other "prior process"
  ! tendency. setsox mutates the working vmr in place, so the tendency can
  ! only be recovered as a difference -- the del_h2so4_aeruptk bracketing
  ! pattern.
  ! In suite_mam_setsox the computed tendency is compared bitwise against
  ! the captured mam_setsox_vmr_tend_* fields via ncdata_check (the
  ! standalone gasaerexch_rename suite instead ic-injects those captures
  ! into the same registry variable).
  !
  ! Computes the chemistry-workspace slots (solved AND invariant, per
  ! chem_vmr_metadata; invariant slots difference to exactly zero, as setsox
  ! only reads them). Non-workspace slots are skipped -- under method A they
  ! carry mam_vmr_pack's signaling-NaN poison and differencing them would trap
  ! -- and keep the registry initial value (zero).
!> \section arg_table_mam_setsox_tendency_run Argument Table
!! \htmlinclude arg_table_mam_setsox_tendency_run.html
  subroutine mam_setsox_tendency_run(ncol, num_q, deltat, vmr_slot_kind, &
                                     vmr, vmr_presetsox, setsox_vmr_tend, &
                                     errmsg, errflg)
    use chem_vmr_workspace, only: CHEM_VMR_SLOT_NONE

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: num_q
    real(kind_phys),  intent(in)    :: deltat             ! model timestep [s]
    integer,          intent(in)    :: vmr_slot_kind(:)   ! (num_q) workspace role
    real(kind_phys),  intent(in)    :: vmr(:,:,:)         ! (ncol,pver,num_q) working molar mixing ratio (post-setsox)
    real(kind_phys),  intent(in)    :: vmr_presetsox(:,:,:) ! (ncol,pver,num_q) pre-setsox checkpoint
    real(kind_phys),  intent(inout) :: setsox_vmr_tend(:,:,:) ! (ncol,pver,num_q) setsox tendency
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: m

    errmsg = ''
    errflg = 0

    do m = 1, num_q
       if (vmr_slot_kind(m) == CHEM_VMR_SLOT_NONE) cycle
       setsox_vmr_tend(:ncol, :, m) = (vmr(:ncol, :, m) - vmr_presetsox(:ncol, :, m)) / deltat
    end do

  end subroutine mam_setsox_tendency_run

  ! Apply accumulated gas-aerosol exchange and renaming VMR tendencies (dqdt)
  ! to the working vmr array prior to new-particle nucleation and coagulation.
!> \section arg_table_mam_vmr_apply_init Argument Table
!! \htmlinclude arg_table_mam_vmr_apply_init.html
  subroutine mam_vmr_apply_init(errmsg, errflg)
    use ccpp_scheme_utils, only: ccpp_constituent_index

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call ccpp_constituent_index('H2SO4', idx_h2so4, errflg, errmsg)
    if (errflg /= 0) return
    if (idx_h2so4 <= 0) idx_h2so4 = 0

  end subroutine mam_vmr_apply_init

!> \section arg_table_mam_vmr_apply_run Argument Table
!! \htmlinclude arg_table_mam_vmr_apply_run.html
  subroutine mam_vmr_apply_run(ncol, pver, num_q, deltat, top_lev, &
                               dotend, dqdt, vmr, del_h2so4_aeruptk, &
                               errmsg, errflg)
    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    integer,          intent(in)    :: num_q
    real(kind_phys),  intent(in)    :: deltat
    integer,          intent(in)    :: top_lev
    logical,          intent(in)    :: dotend(:)     ! (num_q) shared cluster tendency flags
    real(kind_phys),  intent(in)    :: dqdt(:,:,:)   ! (ncol,pver,num_q) shared cluster vmr tendency
    real(kind_phys),  intent(inout) :: vmr(:,:,:)    ! (ncol,pver,num_q) molar mixing ratio
    real(kind_phys),  intent(out)   :: del_h2so4_aeruptk(:,:) ! (ncol,pver) h2so4 vmr change over the apply [mol mol-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: i, k, l

    errmsg = ''
    errflg = 0

    !REMOVECAM:
    ! Recover del_h2so4_aeruptk (change in H2SO4 VMR from uptake, used by modal_aero_newnuc_ccpp)
    ! as the stored difference vmr_after - vmr_before around the apply loop
    ! rather than dqdt * deltat to remain bit-for-bit with CAM.
    if (idx_h2so4 > 0) then
       del_h2so4_aeruptk(1:ncol,:) = vmr(1:ncol,:,idx_h2so4)
    else
       del_h2so4_aeruptk(:,:) = 0.0_kind_phys
    end if

    do l = 1, num_q
       if (dotend(l)) then
          do k = top_lev, pver
             do i = 1, ncol
                vmr(i,k,l) = vmr(i,k,l) + dqdt(i,k,l)*deltat
             end do
          end do
       end if
    end do

    if (idx_h2so4 > 0) then
       del_h2so4_aeruptk(1:ncol,:) = vmr(1:ncol,:,idx_h2so4) - del_h2so4_aeruptk(1:ncol,:)
    end if
    !REMOVECAM_END

  end subroutine mam_vmr_apply_run

  ! Move the NH3 consumed by the MAM microphysics cluster into the gas-phase
  ! NH4 tracer, as CAM's aero_model_gasaerexch does on exit:
  !
  !     vmr(nh4) = vmr(nh4) + (nh3_entry - vmr(nh3)) ;  vmr(nh4) = max(0, vmr(nh4))
  !
  ! The NH3 at cluster entry is read from the pre-setsox checkpoint: CAM saves
  ! nh3_beg at the top of aero_model_gasaerexch, and nothing modifies the
  ! gas-phase vmr between that save and CAM's own pre-setsox copy (qqcw2vmr
  ! only fills the cloud-borne array), so the checkpoint carries the identical
  ! value bit for bit.
  !
  ! The mechanisms that carry NH4 (the trop_strat families) have no ammonium
  ! aerosol species, so NH4 stands in for the ammonium formed from the NH3
  ! taken up in cloud water by setsox; it is removed by wet deposition and by
  ! the stratospheric tau loss. The statement order is CAM's, for bitwise
  ! agreement. Placed after the last cluster member (coag) and before
  ! chem_negtrc. Dormant when the species pair is absent (trop_mam4).
!> \section arg_table_mam_nh4_from_nh3_init Argument Table
!! \htmlinclude mam_nh4_from_nh3_init.html
  subroutine mam_nh4_from_nh3_init(amIRoot, iulog, vmr_slot_kind, errmsg, errflg)
    use ccpp_scheme_utils,  only: ccpp_constituent_index
    use chem_vmr_workspace, only: CHEM_VMR_SLOT_SOLVED

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    integer,          intent(in)  :: vmr_slot_kind(:) ! workspace role of each constituent
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! Not-found returns the framework's unassigned index (< 0). CAM resolves
    ! both with get_spc_ndx, so only solution species count: a prescribed
    ! (invariant) NH3 has no index there and leaves NH4 untouched.
    call ccpp_constituent_index('NH3', idx_nh3, errflg, errmsg)
    if (errflg /= 0) return
    call ccpp_constituent_index('NH4', idx_nh4, errflg, errmsg)
    if (errflg /= 0) return
    if (idx_nh3 > 0) then
       if (vmr_slot_kind(idx_nh3) /= CHEM_VMR_SLOT_SOLVED) idx_nh3 = -1
    end if
    if (idx_nh4 > 0) then
       if (vmr_slot_kind(idx_nh4) /= CHEM_VMR_SLOT_SOLVED) idx_nh4 = -1
    end if

    if (amIRoot) then
       if (idx_nh3 > 0 .and. idx_nh4 > 0) then
          write(iulog, '(a)') 'mam_nh4_from_nh3: NH3 consumed by the ' // &
               'aerosol cluster is moved into NH4 (CAM aero_model_gasaerexch)'
       else
          write(iulog, '(a)') 'mam_nh4_from_nh3: no NH3/NH4 solution ' // &
               'species pair, NH4 bookkeeping is dormant'
       end if
    end if

  end subroutine mam_nh4_from_nh3_init

!> \section arg_table_mam_nh4_from_nh3_run Argument Table
!! \htmlinclude mam_nh4_from_nh3_run.html
  subroutine mam_nh4_from_nh3_run(ncol, vmr_presetsox, vmr, errmsg, errflg)
    integer,          intent(in)    :: ncol
    real(kind_phys),  intent(in)    :: vmr_presetsox(:,:,:) ! (ncol,pver,num_q) pre-setsox checkpoint
    real(kind_phys),  intent(inout) :: vmr(:,:,:)           ! (ncol,pver,num_q) working molar mixing ratio
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    if (idx_nh3 > 0 .and. idx_nh4 > 0) then
       vmr(:ncol,:,idx_nh4) = vmr(:ncol,:,idx_nh4) + &
            (vmr_presetsox(:ncol,:,idx_nh3) - vmr(:ncol,:,idx_nh3))
       vmr(:ncol,:,idx_nh4) = max(0._kind_phys, vmr(:ncol,:,idx_nh4))
    end if

  end subroutine mam_nh4_from_nh3_run

end module modal_aero_gasaerexch_interstitials
