module chem_zonal_boundarydata
!---------------------------------------------------------------------
! Reader for zonal monthly boundary datasets: the (lat x lev x 12)
! climatologies prescribing the ghg chemistry loss frequencies
! (bndtvg) and the Lyman-alpha H2O loss rate (h2orates).
!
! This is the zonal branch of CAM's boundarydata.F90 kept operation
! for operation so the ported ghg chemistry reproduces CAM's values:
! - init reads the 12 monthly fields and interpolates each month to
!   the physics columns exactly as CAM's lininterp2d2d applies the two
!   weight sets: vertically first, in the log-pressure height
!   7km*log(1e5/p) of the file levels against the reference midpoint
!   pressures, zero outside the file's vertical range; then in
!   latitude, in degrees, with boundary-value extrapolation.
! - update linearly interpolates the two bracketing months to the
!   current calendar day (365-day year, cyclic over December-January)
!   into datainst, as CAM's boundarydata_update.
!
! CAM holds only the two bracketing months and re-reads the file at
! each month crossing; holding all 12 interpolated months gives the
! same values without mid-run reads.
!
! CAM interpolates to the unique latitudes of each chunk and maps back
! to columns through latmapback; interpolating to each column latitude
! directly gives bitwise identical values because every operation is
! elementwise in the latitude index.
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: zonal_boundarydata_t
  public :: zonal_boundarydata_init
  public :: zonal_boundarydata_update
  public :: zonal_boundarydata_final

  ! these datasets are monthly climatologies (CAM boundarydata ptrtim)
  integer, parameter :: num_months = 12

  type :: zonal_boundarydata_t
    integer :: fieldcnt = 0 ! number of fields read from the dataset
    ! bracketing months of the last update (CAM boundarydata nm/np)
    integer :: nm = 0
    integer :: np = 0
    ! mid-month calendar days of the 12 monthly samples
    real(kind_phys), allocatable :: cdates(:)
    ! monthly fields interpolated to the columns: (column, level, month, field)
    real(kind_phys), allocatable :: fields(:,:,:,:)
    ! time-interpolated fields of the current timestep: (column, level, field)
    real(kind_phys), allocatable :: datainst(:,:,:)
  end type zonal_boundarydata_t

  ! ccpp_io_reader error code returned for a variable absent from the file,
  ! tolerated when probing optional variables
  integer, parameter :: missing_variable_error_code = 3

contains

  subroutine zonal_boundarydata_init(bnddata, filepath, fieldnames, ncol, lat, &
       pi, pref_mid, amIRoot, iulog, errmsg, errflg)

    use ccpp_io_reader,    only: abstract_netcdf_reader_t, create_netcdf_reader_t
    use chem_interp_utils, only: lat_interp_init, vert_interp_init, interp_2d2d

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
    integer,         allocatable :: lat_jjm(:), lat_jjp(:)
    real(kind_phys), allocatable :: lat_wgts(:), lat_wgtn(:)
    integer,         allocatable :: lev_kkm(:), lev_kkp(:)
    real(kind_phys), allocatable :: lev_wgts(:), lev_wgtn(:)

    integer            :: nlat, nlev, pver
    integer            :: f, j, k, n
    character(len=512) :: read_errmsg
    character(len=*), parameter :: subname = 'zonal_boundarydata_init: '

    errmsg = ''
    errflg = 0

    bnddata%fieldcnt = size(fieldnames)
    pver = size(pref_mid)

    ! CAM boundarydata_read starting state for the month bracket search
    bnddata%nm = num_months
    bnddata%np = 1

    if (amIRoot) then
      write(iulog, *) subname // 'reading zonal boundary dataset: ', trim(filepath)
    end if

    reader => create_netcdf_reader_t()
    call reader%open_file(trim(filepath), read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot open "' // trim(filepath) // '": ' // trim(read_errmsg)
      return
    end if

    !-----------------------------------------------------------------------
    ! ... dataset time coordinate: 12 monthly samples covering the year
    !-----------------------------------------------------------------------
    call reader%get_var('date', dates, read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot read date coordinate of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      return
    end if
    if (size(dates) /= num_months) then
      write(errmsg, '(3a,i0,a,i0)') subname, trim(filepath), &
           ' has ', size(dates), ' time samples; a monthly climatology must have ', num_months
      errflg = 1
      return
    end if

    call reader%get_var('datesec', datesecs, read_errmsg, errflg)
    if (errflg == missing_variable_error_code) then
      errflg = 0
      allocate (datesecs(num_months), stat=errflg, errmsg=errmsg)
      if (errflg /= 0) then
        errmsg = subname // 'failed to allocate datesecs: ' // trim(errmsg)
        return
      end if
      datesecs(:) = 0
    else if (errflg /= 0) then
      errmsg = subname // 'cannot read datesec of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      return
    end if

    if (mod(dates(1), 10000)/100 /= 1) then
      errmsg = subname // 'error when cycling data: 1st month must be 1 in "' // &
               trim(filepath) // '"'
      errflg = 1
      return
    end if
    if (mod(dates(num_months), 10000)/100 /= 12) then
      errmsg = subname // 'error when cycling data: last month must be 12 in "' // &
               trim(filepath) // '"'
      errflg = 1
      return
    end if

    allocate (bnddata%cdates(num_months), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate cdates: ' // trim(errmsg)
      return
    end if
    do n = 1, num_months
      call bnddyi(dates(n), datesecs(n), bnddata%cdates(n), errmsg, errflg)
      if (errflg /= 0) then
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
      return
    end if
    nlat = size(file_lat)

    call reader%get_var('lev', file_lev, read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot read lev coordinate of "' // &
               trim(filepath) // '": ' // trim(read_errmsg)
      return
    end if
    nlev = size(file_lev)

    ! The file latitudes are in degrees: convert the column latitudes to
    ! degrees as CAM does, rather than the file's to radians, for bitwise
    ! identical weights.
    allocate (lat_deg(ncol), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate lat_deg: ' // trim(errmsg)
      return
    end if
    do j = 1, ncol
      lat_deg(j) = lat(j)*180._kind_phys/pi
    end do

    ! The file levels are hybrid midpoint values 1000*(A+B) in millibars:
    ! convert to pascals, then both grids to the log-pressure height CAM
    ! interpolates in.
    allocate (pin(nlev), zi(nlev), zo(pver), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate level coordinates: ' // trim(errmsg)
      return
    end if
    pin(:) = file_lev(:)*100._kind_phys
    do k = 1, nlev
      zi(k) = 7.0e3_kind_phys*log(1.0e5_kind_phys/pin(k))
    end do
    do k = 1, pver
      zo(k) = 7.0e3_kind_phys*log(1.0e5_kind_phys/pref_mid(k))
    end do

    allocate (lat_jjm(ncol), lat_jjp(ncol), lat_wgts(ncol), lat_wgtn(ncol), &
              lev_kkm(pver), lev_kkp(pver), lev_wgts(pver), lev_wgtn(pver), &
              stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate interpolation weights: ' // trim(errmsg)
      return
    end if

    call lat_interp_init(file_lat, nlat, lat_deg, ncol, lat_jjm, lat_jjp, &
         lat_wgts, lat_wgtn, iulog, errmsg, errflg)
    if (errflg /= 0) then
      return
    end if

    call vert_interp_init(zi, nlev, zo, pver, lev_kkm, lev_kkp, &
         lev_wgts, lev_wgtn, errmsg, errflg)
    if (errflg /= 0) then
      return
    end if

    !-----------------------------------------------------------------------
    ! ... read all 12 months of every field and interpolate to the columns
    !-----------------------------------------------------------------------
    allocate (bnddata%fields(ncol, pver, num_months, bnddata%fieldcnt), &
              stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate fields: ' // trim(errmsg)
      return
    end if

    do f = 1, bnddata%fieldcnt
      call reader%get_var(trim(fieldnames(f)), wrk, read_errmsg, errflg)
      if (errflg /= 0) then
        errmsg = subname // 'failed to read "' // trim(fieldnames(f)) // &
                 '" from file "' // trim(filepath) // '": ' // trim(read_errmsg)
        return
      end if
      if (size(wrk, 1) /= 1) then
        errmsg = subname // 'longitude dependence not implemented for "' // &
                 trim(fieldnames(f)) // '" in "' // trim(filepath) // '"'
        errflg = 1
        return
      end if
      if (size(wrk, 2) /= nlev .or. size(wrk, 3) /= nlat .or. size(wrk, 4) /= num_months) then
        errmsg = subname // 'variable "' // trim(fieldnames(f)) // '" in "' // &
                 trim(filepath) // '" is not dimensioned (lon, lev, lat, time)'
        errflg = 1
        return
      end if

      do n = 1, num_months
        call interp_2d2d(transpose(wrk(1, :, :, n)), nlat, nlev, &
             bnddata%fields(:, :, n, f), ncol, pver, &
             lat_jjm, lat_jjp, lat_wgts, lat_wgtn, &
             lev_kkm, lev_kkp, lev_wgts, lev_wgtn)
      end do
    end do

    call reader%close_file(read_errmsg, errflg)
    if (errflg /= 0) then
      errmsg = subname // 'cannot close "' // trim(filepath) // '": ' // trim(read_errmsg)
      return
    end if
    deallocate (reader)

    allocate (bnddata%datainst(ncol, pver, bnddata%fieldcnt), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) then
      errmsg = subname // 'failed to allocate datainst: ' // trim(errmsg)
      return
    end if
    ! defined only after the first update; zeroed against accidental reads
    bnddata%datainst(:, :, :) = 0._kind_phys

  end subroutine zonal_boundarydata_init

  ! Time interpolation of the monthly fields to the current calendar day,
  ! into datainst (CAM's boundarydata_update).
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

  ! Find the months whose mid-month days bracket calday, cycling over the
  ! December-January boundary (CAM's get_data_bounding_date_indices).
  ! nm/np are retained between calls so an unchanged bracket returns early.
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

  ! Linear time interpolation factors between the bracketing mid-month days,
  ! assuming a cycled 365-day year (CAM's get_timeinterp_factors with
  ! cycflag true).  fact1 weights the rearward month, fact2 the forward one.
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

  ! Convert a yyyymmdd date and seconds of day to a fractional day of year,
  ! using the 365-day calendar day table (CAM's bnddyi).
  subroutine bnddyi(ncdate, ncsec, doy, errmsg, errflg)

    integer,          intent(in)  :: ncdate ! date as yymmdd or yyyymmdd
    integer,          intent(in)  :: ncsec  ! seconds of day
    real(kind_phys),  intent(out) :: doy    ! day of year
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: mnth, mday
    ! day number of the year before the first day of each month
    integer, parameter :: jdcon(12) = &
         (/ 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 /)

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
