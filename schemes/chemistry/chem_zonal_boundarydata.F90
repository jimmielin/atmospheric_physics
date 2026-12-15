module chem_zonal_boundarydata
!---------------------------------------------------------------------
! Reader for zonal monthly climatology datasets (lat x lev x 12), used
! for prescribed GHG loss frequencies (bndtvg) and Lyman-alpha H2O loss
! rates (h2orates).
!
! Init reads all 12 months and interpolates each vertically in
! log-pressure height 7 km * log(1e5 / p) (zero outside file range),
! then in latitude (nearest-boundary extrapolation). Update linearly
! interpolates the two bracketing months to the current 365-day calendar
! day (cyclic across Dec-Jan).
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: zonal_boundarydata_t
  public :: zonal_boundarydata_init
  public :: zonal_boundarydata_update
  public :: zonal_boundarydata_final

  integer, parameter :: num_months = 12

  type :: zonal_boundarydata_t
    integer :: fieldcnt = 0
    integer :: nm = 0       ! rearward bracketing month
    integer :: np = 0       ! forward bracketing month
    real(kind_phys), allocatable :: cdates(:)       ! mid-month calendar days (12)
    real(kind_phys), allocatable :: fields(:,:,:,:) ! (ncol, pver, 12, fieldcnt)
    real(kind_phys), allocatable :: datainst(:,:,:) ! (ncol, pver, fieldcnt)
  end type zonal_boundarydata_t

  ! ccpp_io_reader error code returned for a variable absent from the file,
  ! tolerated when probing optional variables
  integer, parameter :: missing_variable_error_code = 3

contains

  subroutine zonal_boundarydata_init(bnddata, filepath, fieldnames, ncol, lat, &
       pi, pref_mid, amIRoot, iulog, errmsg, errflg)

    use ccpp_io_reader, only: abstract_netcdf_reader_t, create_netcdf_reader_t

    ! Host model dependency for interpolation:
    use interpolate_data, only: interp_type, lininterp_init, lininterp, lininterp_finish, &
                                extrap_method_zero, extrap_method_bndry

    type(zonal_boundarydata_t), intent(out) :: bnddata
    character(len=*), intent(in)  :: filepath      ! resolved local path of the dataset
    character(len=*), intent(in)  :: fieldnames(:) ! netCDF variable names to read
    integer,          intent(in)  :: ncol          ! number of columns [count]
    real(kind_phys),  intent(in)  :: lat(:)        ! latitude of columns [rad]
    real(kind_phys),  intent(in)  :: pi            ! pi constant [1]
    real(kind_phys),  intent(in)  :: pref_mid(:)   ! reference midpoint pressures [Pa]
    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    ! local variables
    class(abstract_netcdf_reader_t), pointer :: reader

    integer,         allocatable :: dates(:), datesecs(:)
    real(kind_phys), allocatable :: file_lat(:), file_lev(:)
    real(kind_phys), allocatable :: wrk(:,:,:,:)
    real(kind_phys), allocatable :: pin(:), zi(:), zo(:), lat_deg(:)
    type(interp_type)            :: lat_wgts, lev_wgts
    logical                      :: file_open, lat_wgts_built, lev_wgts_built

    integer            :: nlat, nlev, pver
    integer            :: f, j, k, n
    character(len=512) :: read_errmsg
    character(len=*), parameter :: subname = 'zonal_boundarydata_init: '

    errmsg = ''
    errflg = 0
    nullify(reader)
    file_open = .false.
    lat_wgts_built = .false.
    lev_wgts_built = .false.

    bnddata%fieldcnt = size(fieldnames)
    pver = size(pref_mid)

    bnddata%nm = num_months
    bnddata%np = 1

    if (amIRoot) then
      write(iulog, *) subname // 'reading zonal boundary dataset: ', trim(filepath)
    end if

    reader => create_netcdf_reader_t()
    call reader%open_file(trim(filepath), read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot open "' // trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if
    file_open = .true.

    !-----------------------------------------------------------------------
    ! ... dataset time coordinate: 12 monthly samples covering the year
    !-----------------------------------------------------------------------
    call reader%get_var('date', dates, read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot read date coordinate of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if
    if (size(dates) /= num_months) then
      write(errmsg, '(3a,i0,a,i0)') subname, trim(filepath), &
           ' has ', size(dates), ' time samples; a monthly climatology must have ', num_months
      errflg = 1
      call cleanup()
      return
    end if

    call reader%get_var('datesec', datesecs, read_errmsg, errflg)
    if (errflg == missing_variable_error_code) then
      errflg = 0
      allocate (datesecs(num_months), stat=errflg, errmsg=errmsg)
      if (errflg /= 0) then
        errmsg = subname // 'failed to allocate datesecs: ' // trim(errmsg)
        call cleanup()
        return
      end if
      datesecs(:) = 0
    else if (errflg /= 0) then
      errmsg = subname // 'cannot read datesec of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if

    if (mod(dates(1), 10000)/100 /= 1) then
      errmsg = subname // 'error when cycling data: 1st month must be 1 in "' // &
               trim(filepath) // '"'
      errflg = 1
      call cleanup()
      return
    end if
    if (mod(dates(num_months), 10000)/100 /= 12) then
      errmsg = subname // 'error when cycling data: last month must be 12 in "' // &
               trim(filepath) // '"'
      errflg = 1
      call cleanup()
      return
    end if

    allocate (bnddata%cdates(num_months), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate cdates: ' // trim(errmsg)
      call cleanup()
      return
    end if
    do n = 1, num_months
      call bnddyi(dates(n), datesecs(n), bnddata%cdates(n), errmsg, errflg)
      if (errflg /= 0) then
        call cleanup()
        return
      end if
    end do

    !-----------------------------------------------------------------------
    ! ... horizontal and vertical interpolation weights to the columns
    !-----------------------------------------------------------------------
    call reader%get_var('lat', file_lat, read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot read lat coordinate of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if
    nlat = size(file_lat)

    call reader%get_var('lev', file_lev, read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot read lev coordinate of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if
    nlev = size(file_lev)

    allocate (lat_deg(ncol), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate lat_deg: ' // trim(errmsg)
      call cleanup()
      return
    end if
    do j = 1, ncol
      lat_deg(j) = lat(j)*180._kind_phys/pi
    end do

    ! File levels are in hPa; convert to log-pressure height [m].
    allocate (pin(nlev), zi(nlev), zo(pver), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate level coordinates: ' // trim(errmsg)
      call cleanup()
      return
    end if
    pin(:) = file_lev(:)*100._kind_phys
    do k = 1, nlev
      zi(k) = 7.0e3_kind_phys*log(1.0e5_kind_phys/pin(k))
    end do
    do k = 1, pver
      zo(k) = 7.0e3_kind_phys*log(1.0e5_kind_phys/pref_mid(k))
    end do

    call lininterp_init(file_lat, nlat, lat_deg, ncol, extrap_method_bndry, lat_wgts)
    lat_wgts_built = .true.

    call lininterp_init(zi, nlev, zo, pver, extrap_method_zero, lev_wgts)
    lev_wgts_built = .true.

    !-----------------------------------------------------------------------
    ! ... read all 12 months of every field and interpolate to the columns
    !-----------------------------------------------------------------------
    allocate (bnddata%fields(ncol, pver, num_months, bnddata%fieldcnt), &
              stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate fields: ' // trim(errmsg)
      call cleanup()
      return
    end if

    do f = 1, bnddata%fieldcnt
      call reader%get_var(trim(fieldnames(f)), wrk, read_errmsg, errflg)
      if (errflg /= 0) then
        errmsg = subname // 'failed to read "' // trim(fieldnames(f)) // &
                 '" from file "' // trim(filepath) // '": ' // trim(read_errmsg)
        call cleanup()
        return
      end if
      if (size(wrk, 1) /= 1) then
        errmsg = subname // 'longitude dependence not implemented for "' // &
                 trim(fieldnames(f)) // '" in "' // trim(filepath) // '"'
        errflg = 1
        call cleanup()
        return
      end if
      if (size(wrk, 2) /= nlev .or. size(wrk, 3) /= nlat .or. size(wrk, 4) /= num_months) then
        errmsg = subname // 'variable "' // trim(fieldnames(f)) // '" in "' // &
                 trim(filepath) // '" is not dimensioned (lon, lev, lat, time)'
        errflg = 1
        call cleanup()
        return
      end if

      do n = 1, num_months
        call lininterp(transpose(wrk(1, :, :, n)), nlat, nlev, &
             bnddata%fields(:, :, n, f), ncol, pver, lat_wgts, lev_wgts)
      end do
    end do

    call reader%close_file(read_errmsg, errflg)
    file_open = .false.
    if (errflg /= 0) then
      errmsg = subname // 'cannot close "' // trim(filepath) // '": ' // trim(read_errmsg)
      call cleanup()
      return
    end if
    call cleanup()

    allocate (bnddata%datainst(ncol, pver, bnddata%fieldcnt), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate datainst: ' // trim(errmsg)
      return
    end if
    bnddata%datainst(:, :, :) = 0._kind_phys

  contains

    subroutine cleanup()
      character(len=512) :: close_errmsg
      integer :: close_errflg

      if (lat_wgts_built) then
        call lininterp_finish(lat_wgts)
        lat_wgts_built = .false.
      end if
      if (lev_wgts_built) then
        call lininterp_finish(lev_wgts)
        lev_wgts_built = .false.
      end if
      if (file_open) then
        call reader%close_file(close_errmsg, close_errflg)
        file_open = .false.
      end if
      if (associated(reader)) then
        deallocate (reader)
        nullify (reader)
      end if
    end subroutine cleanup

  end subroutine zonal_boundarydata_init

  ! Linearly interpolate monthly fields to calday into bnddata%datainst.
  subroutine zonal_boundarydata_update(bnddata, calday, errmsg, errflg)

    type(zonal_boundarydata_t), intent(inout) :: bnddata
    real(kind_phys),  intent(in)  :: calday ! current fractional calendar day of year
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    ! local variables
    integer         :: f
    real(kind_phys) :: fact1, fact2

    errmsg = ''
    errflg = 0

    call get_month_bracket(bnddata%cdates, calday, bnddata%nm, bnddata%np, errmsg, errflg)
    if (errflg /= 0) then
      return
    end if

    call get_month_interp_factors(bnddata%np, bnddata%cdates(bnddata%nm), &
         bnddata%cdates(bnddata%np), calday, fact1, fact2, errmsg, errflg)
    if (errflg /= 0) then
      return
    end if

    do f = 1, bnddata%fieldcnt
      bnddata%datainst(:, :, f) = bnddata%fields(:, :, bnddata%nm, f)*fact1 &
                                  + bnddata%fields(:, :, bnddata%np, f)*fact2
    end do

  end subroutine zonal_boundarydata_update

  subroutine zonal_boundarydata_final(bnddata)

    type(zonal_boundarydata_t), intent(inout) :: bnddata

    if (allocated(bnddata%cdates)) then
      deallocate (bnddata%cdates)
    end if
    if (allocated(bnddata%fields)) then
      deallocate (bnddata%fields)
    end if
    if (allocated(bnddata%datainst)) then
      deallocate (bnddata%datainst)
    end if
    bnddata%fieldcnt = 0
    bnddata%nm = 0
    bnddata%np = 0

  end subroutine zonal_boundarydata_final

  ! Private helpers:

  ! Find the months bracketing calday (cyclic across Dec-Jan), caching nm/np.
  subroutine get_month_bracket(cdates, calday, nm, np, errmsg, errflg)

    real(kind_phys),  intent(in)    :: cdates(:)
    real(kind_phys),  intent(in)    :: calday
    integer,          intent(inout) :: nm, np
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    integer :: n

    errmsg = ''
    errflg = 0

    if (min(nm, np) >= 1 .and. max(nm, np) <= num_months .and. &
        calday > cdates(nm) .and. calday <= cdates(np)) then
      return
    end if
    if ((nm == num_months .and. np == 1) .and. &
        (calday <= cdates(np) .or. calday > cdates(nm))) then
      return
    end if

    if (calday <= cdates(1) .or. calday > cdates(num_months)) then
      nm = num_months
      np = 1
    else
      nm = 0
      do n = 1, num_months - 1
        if (calday > cdates(n) .and. calday <= cdates(n + 1)) then
          nm = n
          np = n + 1
        end if
      end do
      if (nm == 0) then
        write(errmsg, '(a,f14.6,a)') &
             'get_month_bracket: failed to find months bracketing calendar day ', calday, &
             ' in the boundary dataset'
        errflg = 1
        return
      end if
    end if

  end subroutine get_month_bracket

  ! Linear time interpolation weights for a cyclic 365-day year
  ! (fact1 weights rearward month, fact2 forward month).
  subroutine get_month_interp_factors(np1, cdayminus, cdayplus, cday, fact1, fact2, errmsg, errflg)

    integer,          intent(in)  :: np1       ! month index of the forward time slice
    real(kind_phys),  intent(in)  :: cdayminus ! calendar day of rearward time slice
    real(kind_phys),  intent(in)  :: cdayplus  ! calendar day of forward time slice
    real(kind_phys),  intent(in)  :: cday      ! calendar day to be interpolated to
    real(kind_phys),  intent(out) :: fact1
    real(kind_phys),  intent(out) :: fact2
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    real(kind_phys) :: deltat
    real(kind_phys), parameter :: daysperyear = 365._kind_phys

    errmsg = ''
    errflg = 0

    if (np1 < 1) then
      errmsg = 'get_month_interp_factors: input arg np1 must be > 0'
      errflg = 1
      return
    end if
    if ((cday < 1._kind_phys) .or. (cday > (daysperyear + 1._kind_phys))) then
      write(errmsg, '(a,f14.6)') 'get_month_interp_factors: bad cday=', cday
      errflg = 1
      return
    end if

    ! account for December-January interpolation of the cycled year
    if (np1 == 1) then
      deltat = cdayplus + daysperyear - cdayminus
      if (cday > cdayplus) then ! we are in December
        fact1 = (cdayplus + daysperyear - cday)/deltat
        fact2 = (cday - cdayminus)/deltat
      else                      ! we are in January
        fact1 = (cdayplus - cday)/deltat
        fact2 = (cday + daysperyear - cdayminus)/deltat
      end if
    else
      deltat = cdayplus - cdayminus
      fact1 = (cdayplus - cday)/deltat
      fact2 = (cday - cdayminus)/deltat
    end if

    ! sanity check of the factors to within 32-bit roundoff
    if (abs(fact1 + fact2 - 1._kind_phys) > 1.e-6_kind_phys .or. &
        fact1 > 1.000001_kind_phys .or. fact1 < -1.e-6_kind_phys .or. &
        fact2 > 1.000001_kind_phys .or. fact2 < -1.e-6_kind_phys .or. &
        fact1 /= fact1 .or. fact2 /= fact2) then
      write(errmsg, '(a,2f14.6)') 'get_month_interp_factors: bad fact1 and/or fact2=', fact1, fact2
      errflg = 1
      return
    end if

  end subroutine get_month_interp_factors

  ! Convert yyyymmdd + seconds-of-day to fractional 365-day day of year.
  subroutine bnddyi(ncdate, ncsec, doy, errmsg, errflg)

    integer,          intent(in)  :: ncdate ! date as yymmdd or yyyymmdd
    integer,          intent(in)  :: ncsec  ! seconds of day
    real(kind_phys),  intent(out) :: doy    ! day of year
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: mnth, mday
    ! day number of the year before the first day of each month
    integer, parameter :: jdcon(12) = &
         [ 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 ]

    errmsg = ''
    errflg = 0

    mnth = mod(ncdate, 10000)/100
    if (mnth < 1 .or. mnth > 12) then
      write(errmsg, '(a,i0)') 'bnddyi: bad month index=', mnth
      errflg = 1
      return
    end if
    mday = mod(ncdate, 100)
    doy = jdcon(mnth) + mday + ncsec/86400._kind_phys

    if (doy < 1._kind_phys .or. doy > 366._kind_phys) then
      write(errmsg, '(a,f14.6)') 'bnddyi: bad day of year = ', doy
      errflg = 1
      return
    end if

  end subroutine bnddyi

end module chem_zonal_boundarydata
