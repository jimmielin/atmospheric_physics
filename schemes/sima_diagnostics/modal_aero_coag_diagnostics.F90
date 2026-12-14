! Modal aerosol coagulation column tendency history diagnostics (*_sfcoag1).
!
! Integrates the VMR-space coagulation tendency dqdt_coag [s-1] over column
! pressure thickness and scales by MW_i / (g * MW_dry) to output column fluxes
! in [kg m-2 s-1] for mass species and [# m-2 s-1] for mode number species
! (which carry MW = 1.0074 g mol-1; see chem_molar_mass_kgmol).
!
! Registered only for species that participate in coagulation: all species in
! the "from" modes (Aitken, plus primary carbon when present), the accumulation
! mode number, and accumulation-mode mass species that have a name-matched
! "from"-mode partner (the coarse mode does not coagulate).
module modal_aero_coag_diagnostics
   use ccpp_kinds, only: kind_phys

   implicit none
   private

   public :: modal_aero_coag_diagnostics_init
   public :: modal_aero_coag_diagnostics_run

   ! Registered field table (built at init).
   integer                        :: nfld = 0
   character(len=64), allocatable :: fld_name(:)    ! e.g. 'so4_a2_sfcoag1'
   integer,           allocatable :: fld_cidx(:)    ! source constituent index in dqdt_coag
   real(kind_phys),   allocatable :: fld_factor(:)  ! adv_mass/(gravit*mwdry) per field

contains

!> \section arg_table_modal_aero_coag_diagnostics_init Argument Table
!! \htmlinclude arg_table_modal_aero_coag_diagnostics_init.html
   subroutine modal_aero_coag_diagnostics_init(const_props, mwdry, gravit, errmsg, errflg)
      use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
      use mam_mode_metadata,         only: modeptr_aitken_val, modeptr_accum_val, &
                                           modeptr_pcarbon_val, nspec_amode_arr, &
                                           numptr_amode_arr, lmassptr_amode_arr, &
                                           num_mam_constituents

      type(ccpp_constituent_prop_ptr_t), intent(in)  :: const_props(:)
      real(kind_phys),                   intent(in)  :: mwdry   ! dry-air molar mass [g mol-1]
      real(kind_phys),                   intent(in)  :: gravit  ! gravitational acceleration [m s-2]
      character(len=*),                  intent(out) :: errmsg
      integer,                           intent(out) :: errflg

      ! aitken / accum / primary-carbon mode indices (CAM modeptr_*)
      integer :: mait, mpca, macc
      integer :: l, idx

      errmsg = ''
      errflg = 0

      mait = modeptr_aitken_val
      mpca = modeptr_pcarbon_val
      macc = modeptr_accum_val

      allocate(fld_name(num_mam_constituents), fld_cidx(num_mam_constituents), &
               fld_factor(num_mam_constituents), &
               stat=errflg, errmsg=errmsg)
      if (errflg /= 0) return
      nfld = 0

      ! "From" modes: Aitken (always) and primary carbon (when present).
      call add_from_mode(mait, const_props, mwdry, gravit, errmsg, errflg)
      if (errflg /= 0) return
      if (mpca > 0) then
         call add_from_mode(mpca, const_props, mwdry, gravit, errmsg, errflg)
         if (errflg /= 0) return
      end if

      ! "To" mode: accumulation. Mode number always receives coagulating particles;
      ! mass species are included only when they match a "from"-mode species.
      if (macc > 0) then
         call add_field(numptr_amode_arr(macc), .true., const_props, mwdry, gravit, errmsg, errflg)
         if (errflg /= 0) return
         do l = 1, nspec_amode_arr(macc)
            idx = lmassptr_amode_arr(l, macc)
            if (idx <= 0) cycle
            if (has_valid_partner(macc, l, mait) .or. has_valid_partner(macc, l, mpca)) then
               call add_field(idx, .false., const_props, mwdry, gravit, errmsg, errflg)
               if (errflg /= 0) return
            end if
         end do
      end if

   end subroutine modal_aero_coag_diagnostics_init

   ! Register the number field and every mass field of a "from" mode.
   subroutine add_from_mode(m, const_props, mwdry, gravit, errmsg, errflg)
      use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
      use mam_mode_metadata,         only: nspec_amode_arr, numptr_amode_arr, &
                                           lmassptr_amode_arr

      integer,                           intent(in)    :: m
      type(ccpp_constituent_prop_ptr_t), intent(in)    :: const_props(:)
      real(kind_phys),                   intent(in)    :: mwdry
      real(kind_phys),                   intent(in)    :: gravit
      character(len=*),                  intent(inout) :: errmsg
      integer,                           intent(inout) :: errflg

      integer :: l, idx

      if (m <= 0) return

      ! mode number species (numptr_amode(modefrm))
      call add_field(numptr_amode_arr(m), .true., const_props, mwdry, gravit, errmsg, errflg)
      if (errflg /= 0) return

      ! mass species (lspecfrm)
      do l = 1, nspec_amode_arr(m)
         idx = lmassptr_amode_arr(l, m)
         if (idx <= 0) cycle
         call add_field(idx, .false., const_props, mwdry, gravit, errmsg, errflg)
         if (errflg /= 0) return
      end do

   end subroutine add_from_mode

   ! Register a single <name>_sfcoag1 field and record its source index + factor.
   ! is_number selects the #/m2/s vs kg/m2/s units label (mass and number share
   ! the same adv_mass/(gravit*mwdry) scaling; only the label differs, per CAM).
   subroutine add_field(cidx, is_number, const_props, mwdry, gravit, errmsg, errflg)
      use cam_history,               only: history_add_field
      use cam_history_support,       only: horiz_only
      use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t

      integer,                           intent(in)    :: cidx
      logical,                           intent(in)    :: is_number
      type(ccpp_constituent_prop_ptr_t), intent(in)    :: const_props(:)
      real(kind_phys),                   intent(in)    :: mwdry
      real(kind_phys),                   intent(in)    :: gravit
      character(len=*),                  intent(inout) :: errmsg
      integer,                           intent(inout) :: errflg

      character(len=64) :: cname, units
      real(kind_phys)   :: molar_mass

      if (cidx <= 0) return   ! species not present -> no field

      call const_props(cidx)%diagnostic_name(cname, errflg, errmsg)
      if (errflg /= 0) return
      call const_props(cidx)%molar_mass(molar_mass, errflg, errmsg)
      if (errflg /= 0) return

      if (is_number) then
         units = '#/m2/s'
      else
         units = 'kg/m2/s'
      end if

      nfld = nfld + 1
      fld_name(nfld)   = trim(cname) // '_sfcoag1'
      fld_cidx(nfld)   = cidx
      ! CAM: qsrflx = (sum_k dqdt*pdel) * adv_mass/(gravit*mwdry).
      ! adv_mass[g/mol] = molar_mass[kg/mol]*1e3; factor carries the 1/gravit.
      fld_factor(nfld) = molar_mass * 1.0e3_kind_phys / (gravit * mwdry)

      call history_add_field(trim(fld_name(nfld)), &
           trim(cname) // ' modal_aero coagulation column tendency', &
           horiz_only, 'avg', trim(units))

   end subroutine add_field

   ! True when mass species `l` of mode `macc` has a valid constituent partner in mode `mfrm`.
   pure logical function has_valid_partner(macc, l, mfrm) result(found)
      use mam_mode_metadata, only: mam_find_mode_partner, lmassptr_amode_arr

      integer, intent(in) :: macc, l, mfrm
      integer :: iq

      found = .false.
      if (mfrm <= 0) return
      iq = mam_find_mode_partner(macc, l, mfrm)
      if (iq > 0) found = (lmassptr_amode_arr(iq, mfrm) > 0)

   end function has_valid_partner

!> \section arg_table_modal_aero_coag_diagnostics_run Argument Table
!! \htmlinclude arg_table_modal_aero_coag_diagnostics_run.html
   subroutine modal_aero_coag_diagnostics_run(ncol, dqdt_coag, pdel, errmsg, errflg)
      use cam_history, only: history_out_field

      integer,          intent(in)  :: ncol
      real(kind_phys),  intent(in)  :: dqdt_coag(:,:,:)   ! (ncol,pver,num_q) coag vmr tendency [s-1]
      real(kind_phys),  intent(in)  :: pdel(:,:)          ! (ncol,pver) air pressure thickness [Pa]
      character(len=*), intent(out) :: errmsg
      integer,          intent(out) :: errflg

      integer         :: f, k, nlev
      real(kind_phys) :: col(ncol)

      errmsg = ''
      errflg = 0

      ! dqdt_coag is zero above top_lev, so summing over 1..nlev equals summing top_lev..pver.
      nlev = size(dqdt_coag, 2)
      do f = 1, nfld
         col(:) = 0.0_kind_phys
         do k = 1, nlev
            col(:ncol) = col(:ncol) + dqdt_coag(:ncol, k, fld_cidx(f)) * pdel(:ncol, k)
         end do
         col(:ncol) = col(:ncol) * fld_factor(f)
         call history_out_field(trim(fld_name(f)), col)
      end do

   end subroutine modal_aero_coag_diagnostics_run

end module modal_aero_coag_diagnostics
