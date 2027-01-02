! Independent numerical reference shared only by regression tests.
module weibull_reference
  use nrtype, only: wp
  implicit none
  private
  public :: moment
contains
  ! Integrate 2 t exp(-t^2) exp((3+sigma*t)/n) over standardized Weibull
  ! coordinates using eight-point Gauss-Legendre on 24 half-unit panels.
  ! For these parameter sets sigma/n < 2.3 and the tail beyond 12 is negligible.
  pure function moment(sigma,n) result(value)
    complex(wp), intent(in) :: sigma,n
    complex(wp) :: value
    real(wp), parameter :: node(*)=[.1834346424956498_wp,.5255324099163290_wp, &
                                      .7966664774136267_wp,.9602898564975362_wp]
    real(wp), parameter :: wt(*)=[.3626837833783620_wp,.3137066458778873_wp, &
                                    .2223810344533745_wp,.1012285362903763_wp]
    real(wp) :: t
    integer :: panel,d,signum
    value=0
    do panel=0,23
      do d=1,4
        do signum=-1,1,2
          t=(2*panel+1+signum*node(d))/4
          value=value+wt(d)*t*exp((3+sigma*t)/n-t*t)/2
        enddo
      enddo
    enddo
  end function moment
end module weibull_reference
