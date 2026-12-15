
      module trop_strat_mam5_t1s1_chem_mods
!--------------------------------------------------------------
!     	... Basic chemistry parameters and arrays
!     	    Generated for CAM-SIMA: the module name carries the
!     	    mechanism prefix, solution species names live here
!     	    (CAM keeps them in mo_tracname), and the scalar/vector
!     	    run-time flags and the cache class size are not emitted.
!--------------------------------------------------------------

      use ccpp_kinds, only : r8 => kind_phys

      implicit none

      private

      integer, parameter, public :: phtcnt    = 123, &    ! number of photolysis reactions
                            rxntot    = 542, &    ! number of total reactions
                            gascnt    = 419, &    ! number of gas phase reactions
                            nabscol   = 2, &      ! number of absorbing column densities
                            gas_pcnst = 230, &     ! number of "gas phase" species
                            nfs       = 3, &       ! number of "fixed" species
                            relcnt    = 0, &    ! number of relationship species
                            grpcnt    = 0, &    ! number of group members
                            nzcnt     = 2286, & ! number of non-zero matrix entries
                            extcnt    = 13, &    ! number of species with external forcing
                            clscnt1   = 2, &   ! number of species in explicit class
                            clscnt2   = 0, &   ! number of species in hov class
                            clscnt3   = 0, &   ! number of species in ebi class
                            clscnt4   = 228, &   ! number of species in implicit class
                            clscnt5   = 0, &   ! number of species in rodas class
                            indexm    = 1, &    ! index of total atm density in invariant array
                            indexh2o  = 0, &  ! index of water vapor density
                            rxt_tag_cnt = 542, &
                            enthalpy_cnt = 18, &
                            nslvd     = 41

      integer, public   :: clscnt(5)            = 0
      integer, public   :: cls_rxt_cnt(4,5)     = 0
      integer, public   :: clsmap(gas_pcnst,5)  = 0
      integer, public   :: permute(gas_pcnst,5) = 0

      integer, public   :: diag_map(clscnt4)    = 0

      real(r8), public  :: adv_mass(gas_pcnst)  = 0._r8
      real(r8), public  :: crb_mass(gas_pcnst)  = 0._r8
      real(r8), public  :: fix_mass(max(1,nfs))

      real(r8), allocatable, public :: cph_enthalpy(:)
      integer,  allocatable, public :: cph_rid(:)
      integer,  allocatable, public :: num_rnts(:)

      integer, allocatable, public :: rxt_tag_map(:)
      real(r8), allocatable, public :: pht_alias_mult(:,:)
      character(len=32), allocatable, public :: rxt_tag_lst(:)
      character(len=16), allocatable, public :: pht_alias_lst(:,:)
      character(len=16), public              :: inv_lst(max(1,nfs))
      character(len=16), public              :: extfrc_lst(max(1,extcnt))
      logical, public                        :: frc_from_dataset(max(1,extcnt))
      character(len=16), public              :: slvd_lst(max(1,nslvd))
      character(len=16), public              :: solsym(gas_pcnst)   ! solution species names

      integer, parameter, public :: veclen = 32


      end module trop_strat_mam5_t1s1_chem_mods

