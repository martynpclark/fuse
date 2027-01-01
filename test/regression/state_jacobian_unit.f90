! Check the complete instantaneous soil Jacobian, independently of the time integrator.
program state_jacobian_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp
  use model_defn, only: SMODL, NSTATE, CSTATE
  use model_defnames
  use multiparam, only: MPARAM, DPARAM
  use smoothers, only: power_eps
  use work_types, only: fuse_work
  use multi_flux_types, only: FLUXES
  use assign_stt_module, only: assign_stt
  use par_derive_module, only: par_derive
  use soil_evaluate_module, only: evaluate_soil
  implicit none

  integer, parameter :: runoff(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  integer, parameter :: baseflow(*)=[iopt_topmodel_q,iopt_direct_qbs]
  character(8), parameter :: names(*)=[character(8) :: 'VIC','PRMS','TOPMODEL']
  real(wp), parameter :: scale(*)=[200._wp,400._wp]
  real(wp), parameter :: rain(*)=[0._wp,0._wp,10._wp,10._wp,100._wp,500._wp]
  real(wp), parameter :: pet(*) =[0._wp,5._wp, 0._wp, 5._wp,  5._wp,  5._wp]
  real(wp), parameter :: upper(*)=[0._wp,1.e-10_wp,1.e-6_wp,.01_wp,.499_wp,.5_wp,.501_wp,.9_wp, &
                                  .949_wp,.95_wp,.951_wp,.975_wp,1._wp-1.e-6_wp,1._wp-1.e-10_wp,1._wp]
  real(wp), parameter :: lower(*)=[0._wp,1.e-10_wp,1.e-6_wp,.01_wp,.5_wp,1._wp,2._wp,5._wp]
  type(FLUXES), parameter :: zero_flux=FLUXES( &
    EVAP_0=0._wp,PIN0=0._wp,PTHRU=0._wp,EFF_PPT=0._wp, &
    SATAREA=0._wp,QSURF=0._wp,EVAP_1A=0._wp,EVAP_1B=0._wp, &
    EVAP_1=0._wp,EVAP_2=0._wp,RCHR2EXCS=0._wp,TENS2FREE_1=0._wp, &
    TENS2FREE_2=0._wp,QINTF_1=0._wp,QPERC_12=0._wp,QBASE_2=0._wp, &
    QBASE_2A=0._wp,QBASE_2B=0._wp,OFLOW_1=0._wp,OFLOW_2=0._wp, &
    OFLOW_2A=0._wp,OFLOW_2B=0._wp,ERR_WATR_1=0._wp,ERR_TENS_1=0._wp, &
    ERR_FREE_1=0._wp,ERR_TENS_1A=0._wp,ERR_TENS_1B=0._wp,ERR_WATR_2=0._wp, &
    ERR_TENS_2=0._wp,ERR_FREE_2=0._wp,ERR_FREE_2A=0._wp,ERR_FREE_2B=0._wp, &
    CHK_TIME=0._wp)
  type(fuse_work) :: work
  real(wp) :: x(2),maxError(2,2)
  integer :: iRunoff,iBase,i,j,k,nCase

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  if(NSTATE/=2) error stop 'expected two soil stores'
  allocate(work%adj%df_dS(NSTATE))
  work%adj%df_dS=zero_flux
  work%step%flux=zero_flux
  MPARAM%MAXWATR_1=scale(1)
  MPARAM%MAXWATR_2=scale(2)
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%TISHAPE=2._wp

  do iRunoff=1,size(runoff)
    SMODL%iQSURF=runoff(iRunoff)
    do iBase=1,size(baseflow)
      SMODL%iQBSAT=baseflow(iBase)
      nCase=0
      maxError=0._wp
      MPARAM%BASERTE=merge(500._wp,2._wp,SMODL%iQBSAT==iopt_topmodel_q)
      MPARAM%FRACTEN=.5_wp
      MPARAM%SAREAMAX=.5_wp
      MPARAM%AXV_BEXP=.25_wp
      MPARAM%LOGLAMB=5._wp
      MPARAM%QB_POWR=2._wp
      MPARAM%PERCRTE=10._wp
      MPARAM%PERCEXP=1.5_wp
      call derive()
      do k=1,size(rain)
        do j=1,size(lower)
          do i=1,size(upper)
            call checkState(upper(i),lower(j),rain(k),pet(k))
          enddo
        enddo
      enddo
      call checkOptions()
      print '(a,1x,a,i6,a)',trim(names(iRunoff)),merge('derived','direct ',iBase==1),nCase,' matrices'
      print '(a,4es12.3)','  max |error| / tolerance (11,12,21,22): ',transpose(maxError)
    enddo
  enddo
  print '(a)','state_jacobian_unit PASS'

contains

  subroutine checkState(chi1,chi2,p,e)
    real(wp), intent(in) :: chi1,chi2,p,e
    real(wp) :: f(2),g(2),jac(2,2),fd(2),tol(2),loss(2),err(2),accuracy(2)
    integer :: col
    logical :: edge

    x=scale*[chi1,chi2]
    work%step%flux%EFF_PPT=p
    work%step%force%PET=e
    call evaluate_soil(work,x,f,jac)
    call require(all(ieee_is_finite(jac)).and.all(ieee_is_finite(f)),'nonfinite evaluation')
    call require(jac(1,1)<=0.and.jac(1,2)<=0.and.jac(2,1)>=0.and.jac(2,2)<=0,'Jacobian signs')
    if(SMODL%iQSURF/=iopt_tmdl_param.or.p==0.or.chi2==0.or.chi1==1)then
      call require(jac(1,2)==0,'unexpected groundwater coupling')
    else if(chi2==1.and.chi1==.975_wp)then
      call require(jac(1,2)<0,'missing TOPMODEL coupling during overflow')
    endif

    ! Percolation cancels in the derivative of total storage.
    associate(dq=>work%adj%df_dS)
      loss=dq%QSURF+dq%OFLOW_1+dq%EVAP_1+dq%QBASE_2
    end associate
    call require(all(abs(sum(jac,dim=1)+loss)<=64*epsilon(1._wp)*max(1._wp,sum(abs(jac),dim=1))), &
                 'column water balance')
    call evaluate_soil(work,x,g)
    call require(all(g==f),'requesting derivatives changed the tendencies')

    do col=1,2
      call differences(col,g,fd,accuracy)
      edge=x(col)<=1.e-5_wp*scale(col).or.(col==1.and.chi1>=.99999_wp)
      tol=merge(10._wp,1._wp,edge)*(1.e-9_wp+1.e-6_wp*abs(fd))
      err=abs(jac(:,col)-fd)
      if(any(err>tol.or.accuracy>tol))then
        print *, 'column, analytical, numerical',col,jac(:,col),fd
        print *, 'error, estimated FD uncertainty, tolerance',err,accuracy,tol
        call require(.false.,'Jacobian mismatch or unresolved finite difference')
      endif
      maxError(:,col)=max(maxError(:,col),err/tol)
    enddo
    nCase=nCase+1
  end subroutine checkState

  subroutine checkOptions()
    real(wp), parameter :: b(*)=[.001_wp,.25_wp,1._wp,2._wp,3._wp]
    real(wp), parameter :: frac(*)=[.25_wp,.5_wp,.975_wp], area(*)=[.1_wp,.5_wp,1._wp]
    real(wp), parameter :: rate(*)=[1._wp,10._wp,100._wp], power(*)=[1._wp,1.5_wp,3._wp]
    real(wp), parameter :: n(*)=[1._wp,1.1_wp,2._wp,4._wp,6._wp], lambda(*)=[5._wp,7._wp,9._wp]
    real(wp) :: sat,f(2),g(2),jac(2,2),other(2,2)
    integer :: a,l

    ! Exchange both rows and columns. Clear inactive slots when changing the state layout.
    call checkState(.975_wp,1._wp,10._wp,5._wp)
    call evaluate_soil(work,x,f,jac)
    CSTATE(1:2)=CSTATE(2:1:-1)
    work%adj%df_dS=zero_flux
    call evaluate_soil(work,x(2:1:-1),g,other)
    call require(all(g==f(2:1:-1)).and.all(other==jac(2:1:-1,2:1:-1)),'state order')
    CSTATE(1:2)=CSTATE(2:1:-1)
    work%adj%df_dS=zero_flux

    if(SMODL%iQBSAT==iopt_topmodel_q)then
      SMODL%iQBSAT=iopt_direct_qbs
      MPARAM%BASERTE=DPARAM%QBSAT
      call derive()
      call evaluate_soil(work,x,g,other)
      call require(all(g==f).and.all(other==jac),'equivalent direct QBSAT')
      SMODL%iQBSAT=iopt_topmodel_q
      MPARAM%BASERTE=500._wp
      call derive()
    endif

    if(SMODL%iQSURF==iopt_tmdl_param)then
      sat=DPARAM%POWLAMB*exp(-3._wp/MPARAM%QB_POWR)
      call checkState(.5_wp,sat*.999_wp,100._wp,5._wp)
      call checkState(.5_wp,sat,100._wp,5._wp)
      call checkState(.5_wp,sat*1.001_wp,100._wp,5._wp)
      call require(work%adj%df_dS(2)%QSURF==0,'slope above full saturation')
    endif
    do a=1,size(b)
      MPARAM%AXV_BEXP=b(a)
      MPARAM%QB_POWR=n(a)
      do l=1,size(frac)
        MPARAM%FRACTEN=frac(l)
        MPARAM%SAREAMAX=area(l)
        MPARAM%LOGLAMB=lambda(l)
        MPARAM%PERCRTE=rate(l)
        MPARAM%PERCEXP=power(l)
        call derive()
        call checkState(frac(l),1._wp,100._wp,5._wp)
        call checkState(.975_wp,.5_wp,10._wp,0._wp)
        call checkState(0._wp,0._wp,0._wp,5._wp)
        call checkState(1._wp,1._wp,10._wp,5._wp)
      enddo
    enddo
  end subroutine checkOptions

  ! Differentiate only tendencies. Choose the most stable adjacent step pair
  ! independently for each row, without consulting the analytical Jacobian.
  subroutine differences(col,f,fd,accuracy)
    integer, intent(in) :: col
    real(wp), intent(in) :: f(2)
    real(wp), intent(out) :: fd(2),accuracy(2)
    real(wp) :: h,y(2),left(2),right(2),d(2),prev(2),refined(2),last(2),noise(2),score(2)
    integer :: m
    logical :: nearPower,atSaturation

    ! Coarse steps can give a false plateau outside the regularized power law.
    nearPower=x(col)<=10*power_eps*scale(col)
    if(col==1.and.SMODL%iQSURF==iopt_arno_x_vic)then
      nearPower=nearPower.or.scale(1)-x(1)<=10*power_eps*scale(1)
    endif
    ! At full saturation the area is C1. Use the constant-area side at the join.
    atSaturation=.false.
    if(col==2.and.SMODL%iQSURF==iopt_tmdl_param)then
      atSaturation=abs(x(2)/scale(2)-DPARAM%POWLAMB*exp(-3._wp/MPARAM%QB_POWR)) &
                   <=16*epsilon(1._wp)*x(2)/scale(2)
    endif

    fd=0._wp
    accuracy=huge(1._wp)
    h=scale(col)*1.e-3_wp
    do m=1,24
      y=x
      if(atSaturation.or.x(col)<h.or.(col==1.and.x(col)+h>scale(col)))then
        ! Second-order inward stencil at a physical bound.
        if(.not.atSaturation.and.x(col)>=h) h=-h
        y(col)=x(col)+h
        call evaluate_soil(work,y,left)
        y(col)=x(col)+2*h
        call evaluate_soil(work,y,right)
        d=(4*(left-f)-(right-f))/(2*h)
      else
        y(col)=x(col)-h
        call evaluate_soil(work,y,left)
        y(col)=x(col)+h
        call evaluate_soil(work,y,right)
        d=(right-left)/(2*h)
      endif
      call require(all(ieee_is_finite(d)),'nonfinite difference')
      if(m>=2) refined=d+(d-prev)/3
      if(m>=3.and.(.not.nearPower.or.abs(h)<=power_eps*scale(col)/8))then
        noise=epsilon(1._wp)*max(abs(f),abs(left),abs(right))/abs(h)
        score=abs(refined-last)+noise
        where(score<accuracy)
          accuracy=score
          fd=refined
        end where
      endif
      if(m>=2) last=refined
      prev=d
      h=abs(h)/2
    enddo
  end subroutine differences

  subroutine derive()
    integer :: ierr
    character(256) :: message
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop trim(message)
  end subroutine derive

  subroutine require(ok,reason)
    logical, intent(in) :: ok
    character(*), intent(in) :: reason
    if(ok) return
    print *,trim(names(iRunoff)),SMODL%iQBSAT,' S, P, PET',x,work%step%flux%EFF_PPT,work%step%force%PET
    print *, 'FRACTEN, SAREAMAX, b, LOGLAMB, n',MPARAM%FRACTEN,MPARAM%SAREAMAX,MPARAM%AXV_BEXP, &
              MPARAM%LOGLAMB,MPARAM%QB_POWR
    print *, 'PERCRTE, PERCEXP',MPARAM%PERCRTE,MPARAM%PERCEXP
    error stop reason
  end subroutine require
end program state_jacobian_unit
