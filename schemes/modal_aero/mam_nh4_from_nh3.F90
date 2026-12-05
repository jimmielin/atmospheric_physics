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
! chem_negtrc, with mam_vmr_checkpoint_presetsox before setsox providing
! the checkpoint. Dormant when the species pair is absent (trop_mam4).
module mam_nh4_from_nh3
  use ccpp_kinds, only: kind_phys
  implicit none
  private
  public :: mam_nh4_from_nh3_init, mam_nh4_from_nh3_run

  ! Packed-vmr slots of the NH3 and NH4 solution species
  ! (negative when the species is absent or prescribed).
  integer :: idx_nh3 = -1
  integer :: idx_nh4 = -1

contains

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

end module mam_nh4_from_nh3
