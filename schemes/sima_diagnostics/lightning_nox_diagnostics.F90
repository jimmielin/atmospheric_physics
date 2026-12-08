! History output of the lightning_nox scheme, CAM's mo_lightning addfld
! and outfld set. The NO-production fields exist only when the production
! is active (lght_no_prd_factor > 0), as in CAM; the flash-rate fields
! are always present. CAM's NO_Lightning (the production as applied to
! the NO external forcing) is output by chem_extfrc, which owns that
! application.
module lightning_nox_diagnostics
   use ccpp_kinds, only: kind_phys

   implicit none
   private
   save

   public :: lightning_nox_diagnostics_init
   public :: lightning_nox_diagnostics_run

CONTAINS

   !> \section arg_table_lightning_nox_diagnostics_init  Argument Table
   !! \htmlinclude lightning_nox_diagnostics_init.html
   subroutine lightning_nox_diagnostics_init(errmsg, errflg)
      use cam_history,         only: history_add_field
      use cam_history_support, only: horiz_only
      use lightning_nox,       only: calc_nox_prod

      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      errmsg = ''
      errflg = 0

      call history_add_field('FLASHFRQ', 'lightning_flash_frequency', horiz_only, 'inst', 'min-1')
      call history_add_field('CLDHGT', 'convective_cloud_top_height_for_lightning', horiz_only, 'inst', 'km')
      call history_add_field('DCHGZONE', 'depth_of_lightning_discharge_zone', horiz_only, 'inst', 'km')
      call history_add_field('CGIC', 'ratio_of_cloud_to_ground_to_intracloud_lightning_discharges', horiz_only, 'inst', '1')
      call history_add_field('LGHTNG_CLD2GRND', 'cloud_to_ground_lightning_flash_frequency', horiz_only, 'inst', 'min-1')

      if (calc_nox_prod) then
         call history_add_field('LNO_COL_PROD', &
              'column_integrated_nitric_oxide_production_rate_due_to_lightning', horiz_only, 'inst', 'Tg N yr-1')
         call history_add_field('LNO_PROD', &
              'nitric_oxide_production_rate_due_to_lightning', 'lev', 'inst', 'molecules/cm3/s')
         call history_add_field('FLASHENGY', &
              'lightning_flash_energy_dissipation_rate', horiz_only, 'inst', 'J')
      end if

   end subroutine lightning_nox_diagnostics_init

   !> \section arg_table_lightning_nox_diagnostics_run  Argument Table
   !! \htmlinclude lightning_nox_diagnostics_run.html
   subroutine lightning_nox_diagnostics_run( &
      flash_freq, cldhgt, dchgzone, cgic, cld2grnd_flash_freq, &
      glob_prod_no_col, prod_no, flash_energy, &
      errmsg, errflg)

      use cam_history,   only: history_out_field
      use lightning_nox, only: calc_nox_prod

      real(kind_phys),    intent(in)  :: flash_freq(:)           ! lightning flash frequency [min-1]
      real(kind_phys),    intent(in)  :: cldhgt(:)               ! convective cloud top height [km]
      real(kind_phys),    intent(in)  :: dchgzone(:)             ! depth of discharge zone [km]
      real(kind_phys),    intent(in)  :: cgic(:)                 ! cloud-to-ground / intracloud discharge ratio [1]
      real(kind_phys),    intent(in)  :: cld2grnd_flash_freq(:)  ! cloud-to-ground flash frequency [min-1]
      real(kind_phys),    intent(in)  :: glob_prod_no_col(:)     ! column contribution to the global NO production [Tg N yr-1]
      real(kind_phys),    intent(in)  :: prod_no(:,:)            ! NO production rate [molecules cm-3 s-1]
      real(kind_phys),    intent(in)  :: flash_energy(:)         ! energy of flashes per second [J s-1]
      character(len=512), intent(out) :: errmsg
      integer,            intent(out) :: errflg

      errmsg = ''
      errflg = 0

      call history_out_field('FLASHFRQ',        flash_freq)
      call history_out_field('CLDHGT',          cldhgt)
      call history_out_field('DCHGZONE',        dchgzone)
      call history_out_field('CGIC',            cgic)
      call history_out_field('LGHTNG_CLD2GRND', cld2grnd_flash_freq)

      if (calc_nox_prod) then
         call history_out_field('LNO_COL_PROD', glob_prod_no_col)
         call history_out_field('LNO_PROD',     prod_no)
         call history_out_field('FLASHENGY',    flash_energy)
      end if

   end subroutine lightning_nox_diagnostics_run

end module lightning_nox_diagnostics
