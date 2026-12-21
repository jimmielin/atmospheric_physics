! CCPP layer for MAM gas-aerosol exchange (condensation and primary-carbon aging).
module modal_aero_gasaerexch_ccpp
  implicit none
  private

  ! See below why init and run are two scheme names.
  public :: modal_aero_gasaerexch_setup_init
  public :: modal_aero_gasaerexch_ccpp_run

  ! SOA volatility-bin count resolved at setup, sizes the run-phase
  ! per-mode SOA tendency workspace.
  integer :: nsoa_setup = 0

contains

  ! Resolve condensable gas and per-mode aerosol constituent indices,
  ! build the primary-carbon aging (pcage) species transfer pairs,
  ! and call the portable modal_aero_gasaerexch_init.
  !
  ! NOTE: This is a separate scheme from modal_aero_gasaerexch_ccpp so that
  ! coagulation can be tested standalone, which also requires initialization of
  ! pcage without actually running gas-aerosol exchange in the run phase.
!> \section arg_table_modal_aero_gasaerexch_setup_init Argument Table
!! \htmlinclude arg_table_modal_aero_gasaerexch_setup_init.html
  subroutine modal_aero_gasaerexch_setup_init(const_props, &
    rair, mwdry, r_universal, &
    errmsg, errflg)
    use ccpp_kinds, only: kind_phys
    use modal_aero_gasaerexch,     only: modal_aero_gasaerexch_init
    use mam_mode_metadata,         only: ntot_amode_val, nspec_max_val, &
                                         nspec_amode_arr, alnsg_amode_arr, &
                                         specdens_amode_arr, &
                                         specmw_amode_arr, spechygro_arr, &
                                         modeptr_pcarbon_val, modeptr_accum_val, &
                                         lmassptr_amode_arr, numptr_amode_arr, &
                                         spec_type_amode_arr, spec_name_amode_arr, &
                                         soa_bin_info
    use ccpp_scheme_utils,         only: ccpp_constituent_index
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t

    type(ccpp_constituent_prop_ptr_t), intent(in)  :: const_props(:)   ! (num_q)
    real(kind_phys),                   intent(in)  :: rair
    real(kind_phys),                   intent(in)  :: mwdry
    real(kind_phys),                   intent(in)  :: r_universal
    character(len=*),                  intent(out) :: errmsg
    integer,                           intent(out) :: errflg

    integer :: ntot_amode, nspec_max, nsoa, npoa, nsoa_mode, npoa_mode
    integer :: l, n, jsoa, jpoa, idx, gas_idx
    character(len=32) :: spec_name, gas_name

    integer :: idx_h2so4, idx_nh3, idx_msa
    integer, allocatable :: idx_soag(:)
    integer, allocatable :: idx_so4_a(:), idx_nh4_a(:)
    integer, allocatable :: idx_soa_a(:,:), idx_pom_a(:,:)
    real(kind_phys), allocatable :: mw_soa_host(:), mw_poa_host(:)
    integer :: nspecfrm_pcage
    integer, allocatable :: lspecfrm_pcage(:), lspectoo_pcage(:)
    integer :: pcnst_in

    errmsg = ''
    errflg = 0

    ntot_amode = ntot_amode_val
    nspec_max  = nspec_max_val
    pcnst_in   = size(const_props)

    if (ntot_amode < 1) return

    ! Determine maximum SOA and POA bin counts across modes by spec_type.
    nsoa = 0
    npoa = 0
    do n = 1, ntot_amode
      nsoa_mode = 0
      npoa_mode = 0
      do l = 1, nspec_amode_arr(n)
        select case (trim(spec_type_amode_arr(l, n)))
        case ('s-organic')
          nsoa_mode = nsoa_mode + 1
        case ('p-organic')
          npoa_mode = npoa_mode + 1
        end select
      end do
      nsoa = max(nsoa, nsoa_mode)
      npoa = max(npoa, npoa_mode)
    end do
    nsoa_setup = nsoa

    allocate(idx_soag(nsoa), &
             idx_so4_a(ntot_amode), &
             idx_nh4_a(ntot_amode), &
             idx_soa_a(ntot_amode, nsoa), &
             idx_pom_a(ntot_amode, npoa), &
             mw_soa_host(nsoa), &
             mw_poa_host(npoa), &
             lspecfrm_pcage(nspec_max), &
             lspectoo_pcage(nspec_max), &
             stat=errflg, errmsg=errmsg)
    if (errflg /= 0) return

    idx_soag(:)      = 0
    idx_so4_a(:)     = 0
    idx_nh4_a(:)     = 0
    idx_soa_a(:,:)   = 0
    idx_pom_a(:,:)   = 0
    mw_soa_host(:)   = 0.0_kind_phys
    mw_poa_host(:)   = 0.0_kind_phys

    ! Resolve gas-phase species indices (0 is absent)
    ! H2SO4 is required by the portable modal_aero_gasaerexch_init
    call ccpp_constituent_index('H2SO4', idx_h2so4, errflg, errmsg)
    if (errflg /= 0) return
    if (idx_h2so4 <= 0) idx_h2so4 = 0

    ! NH3 and MSA are optional.
    call ccpp_constituent_index('NH3', idx_nh3, errflg, errmsg)
    if (errflg /= 0) return
    if (idx_nh3 <= 0) idx_nh3 = 0

    call ccpp_constituent_index('MSA', idx_msa, errflg, errmsg)
    if (errflg /= 0) return
    if (idx_msa <= 0) idx_msa = 0

    ! Populate per-mode aerosol species constituent indices, SOA gas-phase
    ! partners, and SOA/POA molar masses from mam_mode_metadata. Each SOA
    ! species is placed into its canonical volatility-bin slot jsoa derived
    ! from its species name so that gas pairing and kernel vapor pressures
    ! are independent of species ordering within any mode.
    do n = 1, ntot_amode
      jpoa = 0
      do l = 1, nspec_amode_arr(n)
        idx = lmassptr_amode_arr(l, n)
        select case (trim(spec_type_amode_arr(l, n)))
        case ('sulfate')
          if (idx > 0) idx_so4_a(n) = idx
        case ('ammonium')
          if (idx > 0) idx_nh4_a(n) = idx
        case ('s-organic')
          spec_name = spec_name_amode_arr(l, n)
          call soa_bin_info(spec_name, nsoa, jsoa, gas_name, errmsg, errflg)
          if (errflg /= 0) return

          if (idx_soa_a(n, jsoa) /= 0) then
            errmsg = 'modal_aero_gasaerexch_setup_init: duplicate SOA bin in mode for species ' // &
                     trim(spec_name)
            errflg = 1
            return
          end if
          if (idx > 0) idx_soa_a(n, jsoa) = idx
          mw_soa_host(jsoa) = specmw_amode_arr(l, n)

          call ccpp_constituent_index(trim(gas_name), gas_idx, errflg, errmsg)
          if (errflg /= 0) return
          if (gas_idx <= 0) then
            errmsg = 'modal_aero_gasaerexch_setup_init: no gas-phase constituent ' // &
                     trim(gas_name) // ' to pair with aerosol species ' // trim(spec_name)
            errflg = 1
            return
          end if
          if (idx_soag(jsoa) == 0) then
            idx_soag(jsoa) = gas_idx
          else if (idx_soag(jsoa) /= gas_idx) then
            errmsg = 'modal_aero_gasaerexch_setup_init: conflicting gas-phase partner ' // &
                     trim(gas_name) // ' for aerosol species ' // trim(spec_name)
            errflg = 1
            return
          end if
        case ('p-organic')
          jpoa = jpoa + 1
          if (jpoa <= npoa) then
            if (idx > 0) idx_pom_a(n, jpoa) = idx
            mw_poa_host(jpoa) = specmw_amode_arr(l, n)
          end if
        end select
      end do
    end do

    do jsoa = 1, nsoa
      if (idx_soag(jsoa) <= 0) then
        write(errmsg, '(a,i0,a)') 'modal_aero_gasaerexch_setup_init: SOA bin ', &
             jsoa, ' has no paired gas-phase constituent'
        errflg = 1
        return
      end if
    end do

    ! Primary-carbon aging (pcage) transfer pairs (active when pcarbon, accum,
    ! and accum-mode sulfate exist).
    nspecfrm_pcage = 0
    lspecfrm_pcage(:) = 0
    lspectoo_pcage(:) = 0
    if ((modeptr_pcarbon_val > 0) .and. (modeptr_accum_val > 0)) then
      if (idx_so4_a(modeptr_accum_val) > 0) then
        call resolve_pcage_pairs(modeptr_pcarbon_val, modeptr_accum_val,       &
                                 nspec_amode_arr(modeptr_pcarbon_val),         &
                                 nspecfrm_pcage, lspecfrm_pcage, lspectoo_pcage)
      end if
    end if

    call modal_aero_gasaerexch_init( &
       ntot_amode         = ntot_amode,             &
       nsoa               = nsoa,                   &
       npoa               = npoa,                   &
       nspec_max          = nspec_max,              &
       nspec_amode        = nspec_amode_arr,        &
       modeptr_pcarbon    = modeptr_pcarbon_val,    &
       modeptr_accum      = modeptr_accum_val,      &
       alnsg_amode        = alnsg_amode_arr,        &
       specmw_amode       = specmw_amode_arr,       &
       specdens_amode     = specdens_amode_arr,     &
       spechygro          = spechygro_arr,          &
       idx_h2so4          = idx_h2so4,              &
       idx_nh3            = idx_nh3,                &
       idx_msa            = idx_msa,                &
       idx_soag           = idx_soag,              &
       idx_so4_a          = idx_so4_a,              &
       idx_nh4_a          = idx_nh4_a,              &
       idx_soa_a          = idx_soa_a,              &
       idx_pom_a          = idx_pom_a,              &
       idx_num            = numptr_amode_arr,       &
       idx_mass           = lmassptr_amode_arr,     &
       pcnst_in           = pcnst_in,               &
       nspecfrm_pcage_in  = nspecfrm_pcage,         &
       lspecfrm_pcage_in  = lspecfrm_pcage,         &
       lspectoo_pcage_in  = lspectoo_pcage,         &
       mw_soa_host        = mw_soa_host,            &
       mw_poa_host        = mw_poa_host,            &
       rair               = rair,                   &
       mwdry              = mwdry,                  &
       r_universal        = r_universal,            &
       errmsg             = errmsg,                 &
       errflg             = errflg)
    if (errflg /= 0) return

  end subroutine modal_aero_gasaerexch_setup_init

  ! Resolve primary-carbon aging (pcage) transfer pairs
  ! from the primary-carbon mode (mfrm) to the accumulation mode (mtoo)
  ! by matching constituent names after stripping the trailing mode-index digits
  ! (entry 1 is mode number).
  subroutine resolve_pcage_pairs(mfrm, mtoo, nspec_mfrm, &
                                 nspecfrm, lspecfrm, lspectoo)
    use mam_mode_metadata, only: numptr_amode_arr, lmassptr_amode_arr, &
                                 mam_find_mode_partner

    integer, intent(in)  :: mfrm, mtoo, nspec_mfrm
    integer, intent(out) :: nspecfrm
    integer, intent(out) :: lspecfrm(:)
    integer, intent(out) :: lspectoo(:)

    integer :: iqfrm, iqtoo, lsfrm, lstoo, nspec

    nspecfrm    = 0
    lspecfrm(:) = 0
    lspectoo(:) = 0

    nspec = 0
    aa_iqfrm: do iqfrm = -1, nspec_mfrm

      if (iqfrm == -1) then
        lsfrm = numptr_amode_arr(mfrm)
        lstoo = numptr_amode_arr(mtoo)
      else if (iqfrm == 0) then
        cycle aa_iqfrm
      else
        lsfrm = lmassptr_amode_arr(iqfrm, mfrm)
        iqtoo = mam_find_mode_partner(mfrm, iqfrm, mtoo)
        if (iqtoo > 0) then
          lstoo = lmassptr_amode_arr(iqtoo, mtoo)
        else
          lstoo = 0
        end if
      end if

      if (lsfrm <= 0) cycle aa_iqfrm

      if (lstoo <= 0) lstoo = 0
      nspec = nspec + 1
      lspecfrm(nspec) = lsfrm
      lspectoo(nspec) = lstoo
    end do aa_iqfrm

    nspecfrm = nspec

  end subroutine resolve_pcage_pairs

  ! Wrap the portable run subroutine.
  ! Writes the initial VMR tendency dqdt and flag array dotend for the MAM microphysics cluster.
!> \section arg_table_modal_aero_gasaerexch_ccpp_run Argument Table
!! \htmlinclude arg_table_modal_aero_gasaerexch_ccpp_run.html
  subroutine modal_aero_gasaerexch_ccpp_run(ncol, pver, deltat, top_lev, loffset, &
                                            t, pmid, pdel, gravit, troplev,       &
                                            dgncur_a, dgncur_awet,                &
                                            use_sulfeq, sulfeq, num_q, q,         &
                                            dqdt, dotend, qsrflx_gaexch,          &
                                            errmsg, errflg)
    use ccpp_kinds, only: kind_phys
    use modal_aero_gasaerexch,  only: modal_aero_gasaerexch_run
    use aerosol_properties_mod, only: aerosol_properties
    use aerosol_model_instance, only: get_aerosol_model_props
    use mam_mode_metadata,      only: ntot_amode_val

    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: deltat
    integer,          intent(in)  :: top_lev            ! top level for modal aerosol calculations
    integer,          intent(in)  :: loffset            ! constituent-index offset (0 in the packed-array convention)
    real(kind_phys),  intent(in)  :: t(:,:)             ! (ncol,pver) air temperature at layer centers [K]
    real(kind_phys),  intent(in)  :: pmid(:,:)          ! (ncol,pver) air pressure at layer centers [Pa]
    real(kind_phys),  intent(in)  :: pdel(:,:)          ! (ncol,pver) pressure thickness of layers [Pa]
    real(kind_phys),  intent(in)  :: gravit             ! gravitational acceleration [m s-2]
    integer,          intent(in)  :: troplev(:)         ! (ncol) tropopause vertical index
    real(kind_phys),  intent(in)  :: dgncur_a(:,:,:)    ! (ncol,pver,ntot_amode) dry number mode diameter [m]
    real(kind_phys),  intent(in)  :: dgncur_awet(:,:,:) ! (ncol,pver,ntot_amode) wet number mode diameter [m]
    logical,          intent(in)  :: use_sulfeq         ! use the stratospheric H2SO4 equilibrium treatment
    real(kind_phys),  intent(in)  :: sulfeq(:,:,:)      ! (ncol,pver,ntot_amode) equilibrium H2SO4 mixing ratio [mol mol-1]
    integer,          intent(in)  :: num_q
    real(kind_phys),  intent(in)  :: q(:,:,:)           ! (ncol,pver,num_q) molar mixing ratio
    real(kind_phys),  intent(out) :: dqdt(:,:,:)        ! (ncol,pver,num_q) d(vmr)/dt [s-1]
    logical,          intent(out) :: dotend(:)          ! (num_q) species that receive a tendency
    ! (ncol,num_q) column-integrated gas-aerosol exchange (for the _sfgaex1 diagnostic)
    real(kind_phys),  intent(out) :: qsrflx_gaexch(:,:)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    class(aerosol_properties), pointer :: aero_props
    ! Per-mode SOA uptake tendencies, a required core output. Kept local until
    ! the SOA condensation/evaporation diagnostics (qcon/qevap_gaex) are ported.
    real(kind_phys), allocatable :: dqdt_soa_mode(:,:,:,:)

    errmsg = ''
    errflg = 0

    ! The core takes the H2SO4 condensation sink from the aerosol properties
    ! object (aero_props%gas_uptkrate), shared between the aerosol models.
    call get_aerosol_model_props('modal_aero_gasaerexch_ccpp_run', aero_props, errmsg, errflg)
    if (errflg /= 0) return

    allocate(dqdt_soa_mode(ncol, pver, ntot_amode_val, nsoa_setup), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) return

    call modal_aero_gasaerexch_run( &
       ncol          = ncol,          &
       pver          = pver,          &
       deltat        = deltat,        &
       top_lev       = top_lev,       &
       loffset       = loffset,       &
       aero_props    = aero_props,    &
       t             = t,             &
       pmid          = pmid,          &
       pdel          = pdel,          &
       gravit        = gravit,        &
       troplev       = troplev,       &
       dgncur_a      = dgncur_a,      &
       dgncur_awet   = dgncur_awet,   &
       use_sulfeq    = use_sulfeq,    &
       sulfeq        = sulfeq,        &
       num_q         = num_q,         &
       q             = q,             &
       dqdt          = dqdt,          &
       dotend        = dotend,        &
       qsrflx_gaexch = qsrflx_gaexch, &
       dqdt_soa_mode = dqdt_soa_mode, &
       errmsg        = errmsg,        &
       errflg        = errflg )

  end subroutine modal_aero_gasaerexch_ccpp_run

end module modal_aero_gasaerexch_ccpp
