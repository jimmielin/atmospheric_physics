module chem_interp_utils
!---------------------------------------------------------------------
! Linear interpolation weight builders and 2D applicators for chemistry
! input datasets:
!   lat_interp_init  - 1D weights with nearest-boundary extrapolation
!   lon_interp_init  - 1D weights with cyclic extrapolation over [cmin, cmax]
!   vert_interp_init - 1D weights with zero extrapolation outside range
!   interp_2d        - bilinear interpolation from (lon, lat) to columns
!   interp_2d2d      - separable 2D interpolation (dim 2 first, then dim 1)
!---------------------------------------------------------------------
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: lat_interp_init
  public :: lon_interp_init
  public :: vert_interp_init
  public :: interp_2d
  public :: interp_2d2d

contains

  subroutine lat_interp_init( yin, nin, yout, nout, jjm, jjp, wgts, wgtn, iulog, errmsg, errflg )
    ! 1D linear interpolation weights with nearest-boundary extrapolation.
    integer,          intent(in)  :: nin, nout
    real(kind_phys),  intent(in)  :: yin(:)       ! input mesh
    real(kind_phys),  intent(in)  :: yout(:)      ! output mesh
    integer,          intent(out) :: jjm(:), jjp(:)
    real(kind_phys),  intent(out) :: wgts(:), wgtn(:)
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer         :: j, jj, icount
    logical         :: increasing
    real(kind_phys) :: ratio

    errmsg = ''
    errflg = 0

    if( nin < 2 ) then
       errflg = 1
       errmsg = 'lat_interp_init: must have at least 2 input points for interpolation'
       return
    end if
    increasing = .true.
    icount = 0
    do j = 1,nin-1
       if( yin(j) > yin(j+1) ) icount = icount + 1
    end do
    if( icount == nin-1 ) then
       increasing = .false.
       icount = 0
    end if
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'lat_interp_init: non-monotonic input coordinate array found'
       return
    end if

    jjm(:nout) = 0
    jjp(:nout) = 0
    do j = 1,nout
       if( increasing ) then
          if( yout(j) <= yin(1) ) then
             jjm(j) = 1
             jjp(j) = 1
             wgts(j) = 1._kind_phys
             wgtn(j) = 0._kind_phys
          else if( yout(j) > yin(nin) ) then
             jjm(j) = nin
             jjp(j) = nin
             wgts(j) = 1._kind_phys
             wgtn(j) = 0._kind_phys
          end if
       else
          if( yout(j) > yin(1) ) then
             jjm(j) = 1
             jjp(j) = 1
             wgts(j) = 1._kind_phys
             wgtn(j) = 0._kind_phys
          else if( yout(j) <= yin(nin) ) then
             jjm(j) = nin
             jjp(j) = nin
             wgts(j) = 1._kind_phys
             wgtn(j) = 0._kind_phys
          end if
       end if
    end do

    call interior_weights( yin, nin, yout, nout, increasing, jjm, jjp, wgts, wgtn )

    icount = 0
    do j = 1,nout
       if( jjm(j) == 0 .or. jjp(j) == 0 ) icount = icount + 1
       ratio = wgts(j) + wgtn(j)
       if( ratio < 0.9_kind_phys .or. ratio > 1.1_kind_phys ) then
          write(iulog,*) j, wgts(j), wgtn(j), jjm(j), jjp(j), increasing
          errflg = 1
          errmsg = 'lat_interp_init: bad weight computed'
          return
       end if
    end do
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'lat_interp_init: point found without interp indices'
       return
    end if

  end subroutine lat_interp_init

  subroutine lon_interp_init( yin, nin, yout, nout, cmin, cmax, jjm, jjp, wgts, wgtn, iulog, errmsg, errflg )
    ! 1D linear interpolation weights with cyclic wrap over [cmin, cmax].
    integer,          intent(in)  :: nin, nout
    real(kind_phys),  intent(in)  :: yin(:)       ! input mesh
    real(kind_phys),  intent(in)  :: yout(:)      ! output mesh
    real(kind_phys),  intent(in)  :: cmin, cmax   ! bounds of the cyclic mapping
    integer,          intent(out) :: jjm(:), jjp(:)
    real(kind_phys),  intent(out) :: wgts(:), wgtn(:)
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer         :: j, icount
    logical         :: increasing
    real(kind_phys) :: dyinwrap, avgdyin, ratio

    errmsg = ''
    errflg = 0

    if( nin < 2 ) then
       errflg = 1
       errmsg = 'lon_interp_init: must have at least 2 input points for interpolation'
       return
    end if
    if( cmax <= cmin ) then
       errflg = 1
       errmsg = 'lon_interp_init: cyclic min value must be < max value'
       return
    end if
    increasing = .true.
    icount = 0
    do j = 1,nin-1
       if( yin(j) > yin(j+1) ) icount = icount + 1
    end do
    if( icount == nin-1 ) then
       increasing = .false.
       icount = 0
    end if
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'lon_interp_init: non-monotonic input coordinate array found'
       return
    end if

    jjm(:nout) = 0
    jjp(:nout) = 0

    dyinwrap = yin(1) + (cmax-cmin) - yin(nin)
    avgdyin = abs(yin(nin)-yin(1))/(nin-1._kind_phys)
    ratio = dyinwrap/avgdyin
    if( ratio < 0.9_kind_phys .or. ratio > 1.1_kind_phys ) then
       write(iulog,*) 'Lininterp: Bad dyinwrap value =',dyinwrap,&
            ' avg=', avgdyin, yin(1),yin(nin)
       errflg = 1
       errmsg = 'lon_interp_init: bad dyinwrap value'
       return
    end if

    do j = 1,nout
       if( increasing ) then
          if( yout(j) <= yin(1) ) then
             jjm(j) = nin
             jjp(j) = 1
             wgts(j) = (yin(1)-yout(j))/dyinwrap
             wgtn(j) = (yout(j)+(cmax-cmin) - yin(nin))/dyinwrap
          else if( yout(j) > yin(nin) ) then
             jjm(j) = nin
             jjp(j) = 1
             wgts(j) = (yin(1)+(cmax-cmin)-yout(j))/dyinwrap
             wgtn(j) = (yout(j)-yin(nin))/dyinwrap
          end if
       else
          if( yout(j) > yin(1) ) then
             jjm(j) = nin
             jjp(j) = 1
             wgts(j) = (yin(1)-yout(j))/dyinwrap
             wgtn(j) = (yout(j)+(cmax-cmin) - yin(nin))/dyinwrap
          else if( yout(j) <= yin(nin) ) then
             jjm(j) = nin
             jjp(j) = 1
             wgts(j) = (yin(1)+(cmax-cmin)-yout(j))/dyinwrap
             wgtn(j) = (yout(j)+(cmax-cmin)-yin(nin))/dyinwrap
          end if
       end if
    end do

    call interior_weights( yin, nin, yout, nout, increasing, jjm, jjp, wgts, wgtn )

    icount = 0
    do j = 1,nout
       if( jjm(j) == 0 .or. jjp(j) == 0 ) icount = icount + 1
       ratio = wgts(j) + wgtn(j)
       if( ratio < 0.9_kind_phys .or. ratio > 1.1_kind_phys ) then
          write(iulog,*) j, wgts(j), wgtn(j), jjm(j), jjp(j), increasing
          errflg = 1
          errmsg = 'lon_interp_init: bad weight computed'
          return
       end if
    end do
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'lon_interp_init: point found without interp indices'
       return
    end if

  end subroutine lon_interp_init

  subroutine vert_interp_init( yin, nin, yout, nout, jjm, jjp, wgts, wgtn, errmsg, errflg )
    ! 1D linear interpolation weights with zero extrapolation outside range.
    integer,          intent(in)  :: nin, nout
    real(kind_phys),  intent(in)  :: yin(:)       ! input mesh
    real(kind_phys),  intent(in)  :: yout(:)      ! output mesh
    integer,          intent(out) :: jjm(:), jjp(:)
    real(kind_phys),  intent(out) :: wgts(:), wgtn(:)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: j, icount
    logical :: increasing

    errmsg = ''
    errflg = 0

    if( nin < 2 ) then
       errflg = 1
       errmsg = 'vert_interp_init: must have at least 2 input points for interpolation'
       return
    end if
    increasing = .true.
    icount = 0
    do j = 1,nin-1
       if( yin(j) > yin(j+1) ) icount = icount + 1
    end do
    if( icount == nin-1 ) then
       increasing = .false.
       icount = 0
    end if
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'vert_interp_init: non-monotonic input coordinate array found'
       return
    end if

    jjm(:nout) = 0
    jjp(:nout) = 0
    do j = 1,nout
       if( increasing ) then
          if( yout(j) < yin(1) ) then
             jjm(j) = 1
             jjp(j) = 1
             wgts(j) = 0._kind_phys
             wgtn(j) = 0._kind_phys
          else if( yout(j) > yin(nin) ) then
             jjm(j) = nin
             jjp(j) = nin
             wgts(j) = 0._kind_phys
             wgtn(j) = 0._kind_phys
          end if
       else
          if( yout(j) > yin(1) ) then
             jjm(j) = 1
             jjp(j) = 1
             wgts(j) = 0._kind_phys
             wgtn(j) = 0._kind_phys
          else if( yout(j) < yin(nin) ) then
             jjm(j) = nin
             jjp(j) = nin
             wgts(j) = 0._kind_phys
             wgtn(j) = 0._kind_phys
          end if
       end if
    end do

    call interior_weights( yin, nin, yout, nout, increasing, jjm, jjp, wgts, wgtn )

    icount = 0
    do j = 1,nout
       if( jjm(j) == 0 .or. jjp(j) == 0 ) icount = icount + 1
    end do
    if( icount > 0 ) then
       errflg = 1
       errmsg = 'vert_interp_init: point found without interp indices'
       return
    end if

  end subroutine vert_interp_init

  subroutine interior_weights( yin, nin, yout, nout, increasing, jjm, jjp, wgts, wgtn )
    ! Indices and linear weights for output points inside the input range.
    integer,         intent(in)    :: nin, nout
    real(kind_phys), intent(in)    :: yin(:)
    real(kind_phys), intent(in)    :: yout(:)
    logical,         intent(in)    :: increasing
    integer,         intent(inout) :: jjm(:), jjp(:)
    real(kind_phys), intent(inout) :: wgts(:), wgtn(:)

    integer :: j, jj

    if( increasing ) then
       do j = 1,nout
          do jj = 1,nin-1
             if( yout(j) > yin(jj) .and. yout(j) <= yin(jj+1) ) then
                jjm(j) = jj
                jjp(j) = jj + 1
                wgts(j) = (yin(jj+1)-yout(j))/(yin(jj+1)-yin(jj))
                wgtn(j) = (yout(j)-yin(jj))/(yin(jj+1)-yin(jj))
                exit
             end if
          end do
       end do
    else
       do j = 1,nout
          do jj = 1,nin-1
             if( yout(j) <= yin(jj) .and. yout(j) > yin(jj+1) ) then
                jjm(j) = jj
                jjp(j) = jj + 1
                wgts(j) = (yin(jj+1)-yout(j))/(yin(jj+1)-yin(jj))
                wgtn(j) = (yout(j)-yin(jj))/(yin(jj+1)-yin(jj))
                exit
             end if
          end do
       end do
    end if

  end subroutine interior_weights

  subroutine interp_2d( arrin, n1, n2, arrout, m1, iim, iip, wgtw, wgte, jjm, jjp, wgts, wgtn )
    ! Bilinear interpolation from a (lon, lat) grid to unstructured columns.
    integer,         intent(in)  :: n1, n2, m1
    real(kind_phys), intent(in)  :: arrin(n1,n2)    ! input array of values to interpolate
    integer,         intent(in)  :: iim(:), iip(:), jjm(:), jjp(:)
    real(kind_phys), intent(in)  :: wgtw(:), wgte(:), wgts(:), wgtn(:)
    real(kind_phys), intent(out) :: arrout(m1)      ! interpolated array

    integer :: i

    do i = 1,m1
       arrout(i) = arrin(iim(i),jjm(i))*wgtw(i)*wgts(i)+arrin(iip(i),jjm(i))*wgte(i)*wgts(i) + &
                   arrin(iim(i),jjp(i))*wgtw(i)*wgtn(i)+arrin(iip(i),jjp(i))*wgte(i)*wgtn(i)
    end do

  end subroutine interp_2d

  subroutine interp_2d2d( arrin, n1, n2, arrout, m1, m2, iim, iip, wgts1, wgtn1, jjm, jjp, wgts2, wgtn2 )
    ! Separable 2D interpolation: dimension 2 first, then dimension 1.
    integer,         intent(in)  :: n1, n2, m1, m2
    real(kind_phys), intent(in)  :: arrin(n1,n2)       ! input array of values to interpolate
    integer,         intent(in)  :: iim(:), iip(:)     ! dimension-1 input indices
    real(kind_phys), intent(in)  :: wgts1(:), wgtn1(:) ! dimension-1 weights
    integer,         intent(in)  :: jjm(:), jjp(:)     ! dimension-2 input indices
    real(kind_phys), intent(in)  :: wgts2(:), wgtn2(:) ! dimension-2 weights
    real(kind_phys), intent(out) :: arrout(m1,m2)      ! interpolated array

    integer :: i, j
    real(kind_phys) :: arrtmp(n1,m2)

    do j = 1,m2
       do i = 1,n1
          arrtmp(i,j) = arrin(i,jjm(j))*wgts2(j) + arrin(i,jjp(j))*wgtn2(j)
       end do
    end do

    do j = 1,m2
       do i = 1,m1
          arrout(i,j) = arrtmp(iim(i),j)*wgts1(i) + arrtmp(iip(i),j)*wgtn1(i)
       end do
    end do

  end subroutine interp_2d2d

end module chem_interp_utils
