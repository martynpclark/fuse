program soil_storage_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL,AMODL,CSTATE,NSTATE
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar,DPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_param
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use assign_stt_module, only: assign_stt
  use par_insert_module, only: put_parset
  use par_derive_module
  use multistate_types, only: statev
  use str_2_xtry_module, only: STR_2_XTRY
  use xtry_2_str_module, only: XTRY_2_STR
  implicit none
  ! Binary fractions make the two field-capacity ties exact, including
  ! after perturbing the physical parameters in BUCKETSIZE.
  real(wp), parameter :: h=2._wp**(-12)
  real(wp), parameter :: fill(*)=[0._wp,.25_wp,.5_wp,.75_wp,1._wp]
  integer(i4b) :: i,n,status,models,cases,checks,ierr
  character(256) :: message
  real(wp) :: worst
  type(fuse_param) :: base
  parMeta%RFERR_MLT%nprior=0
  models=0
  cases=0
  checks=0
  worst=0._wp
  call uniquemodl(n)
  do i=1,n
    SMODL=AMODL(i)
    if(SMODL%iRFERR/=iopt_multiplc_e.or.SMODL%iINTRC/=iopt_no_intrcep.or. &
       SMODL%iSNOWM/=iopt_no_snowmod.or.SMODL%iQ_TDH/=iopt_no_routing) cycle
    call classifySoil(SMODL,status)
    if(status==soilRejected) cycle
    models=models+1
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(lParam(numPar:1:-1))
  enddo
  if(models/=288.or.cases/=2*models*size(fill)) error stop 'storage coverage'
  print '(a,i0,a,i0,a,i0,a,es12.4)','soil_storage_unit PASS models=',models,', cases=',cases, &
    ', entries=',checks,', max absolute error=',worst

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    real(wp) :: p(size(list)),trial(size(list)),dc(size(list),nSoilCap),x(NSTATE),xt(NSTATE)
    real(wp) :: scale(NSTATE),f,step,y(10),lo(10),hi(10)
    integer(i4b) :: idx(nParSoil),j,k
    type(statev) :: ds(NSTATE),dp(size(list)),one(max(NSTATE,size(list))),s
    base%param_adjust%FRCHZNE=.375_wp
    base%param_adjust%FPRIMQB=.25_wp
    p=.5_wp
    where(list%parname=='MAXWATR_1') p=128._wp
    where(list%parname=='MAXWATR_2') p=512._wp
    where(list%parname=='FRCHZNE') p=.375_wp
    where(list%parname=='FPRIMQB') p=.25_wp
    where(list%parname=='LOGLAMB') p=5._wp
    where(list%parname=='QB_POWR') p=2._wp
    call setup(p,list)
    base%param_derive=DPARAM
    call soilCapacityDeriv(base,list,idx,dc,ierr,message)
    if(ierr/=0) error stop 'storage capacity gradients'
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_WATR_1); scale(j)=128
      case(iopt_TENS_1,iopt_FREE_1); scale(j)=64
      case(iopt_TENS1A); scale(j)=24
      case(iopt_TENS1B); scale(j)=40
      case(iopt_WATR_2); scale(j)=512
      case(iopt_TENS_2); scale(j)=256
      case(iopt_FREE2A); scale(j)=64
      case(iopt_FREE2B); scale(j)=192
      case default; error stop 'unexpected state'
      end select
    enddo
    ! Unlimited storage can exceed its reference. Check both state orders.
    if(any(SMODL%iARCH2==[iopt_unlimfrc_2,iopt_unlimpow_2]))then
      x=scale/2
      where(CSTATE%iSNAME==iopt_WATR_2) x=1.5_wp*scale
      call XTRY_2_STR(x,s,base%param_derive)
      call STR_2_XTRY(s,xt)
      if(any(xt/=x).or.s%WATR_2/=768._wp.or.s%TENS_2/=256._wp.or.s%FREE_2/=512._wp) &
        error stop 'groundwater above reference'
    endif
    do k=1,size(fill)
      f=fill(k)
      x=scale*f
      ! Vary the layers independently, including opposite sides of the split.
      do j=1,NSTATE
        select case(CSTATE(j)%iSNAME)
        case(iopt_WATR_2,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B)
          x(j)=scale(j)*(1._wp-f)
        end select
      enddo
      call setup(p,list)
      y=forward(x)
      if(y(1)/=128*f.or.y(6)/=512*(1-f)) error stop 'layer totals'
      if(SMODL%iARCH1/=iopt_tension2_1.and.any(y(4:5)/=-9999._wp)) error stop 'upper sentinel'
      if(SMODL%iARCH2/=iopt_tens2pll_2.and.any(y(9:10)/=-9999._wp)) error stop 'lower sentinel'
      DPARAM%MAXTENS_1=1._wp
      DPARAM%MAXTENS_2=2._wp
      call XTRY_2_STR(x,s,base%param_derive,ds,dp,dc)
      call STR_2_XTRY(s,xt)
      if(any(xt/=x)) error stop 'storage round trip'
      if(any(fields(s)/=y)) error stop 'local reconstruction'
      call XTRY_2_STR(x,s,base%param_derive,dState_dS=one(:NSTATE))
      call setup(p,list)
      do j=1,NSTATE
        ! Backward at equality, inward at dry/full limits, centered elsewhere.
        step=merge(h,-h,x(j)==0._wp)
        xt=x
        xt(j)=x(j)+step
        hi=forward(xt)
        lo=y
        if(x(j)>0.and.x(j)<scale(j).and.x(j)/=scale(j)/2)then
          xt(j)=x(j)-step
          lo=forward(xt)
          step=2*step
        endif
        call compare(ds(j),one(j),(hi-lo)/step,'state',j,k)
      enddo
      call XTRY_2_STR(x,s,base%param_derive,dState_dPar=one(:size(p)),dCap_dPar=dc)
      do j=1,size(p)
        trial=p
        trial(j)=p(j)+h
        call setup(trial,list)
        hi=forward(x)
        ! Increasing either total capacity or FRACTEN selects the
        ! tension branch at equality. Keep all primitive states fixed.
        step=h
        lo=y
        if(f/=.5_wp)then
          trial(j)=p(j)-h
          call setup(trial,list)
          lo=forward(x)
          step=2*h
        endif
        call compare(dp(j),one(j),(hi-lo)/step,'parameter',j,k)
      enddo
      cases=cases+1
    enddo
  end subroutine check

  subroutine setup(p,list)
    real(wp), intent(in) :: p(:)
    type(par_id), intent(in) :: list(:)
    call put_parset(p,list,base,ierr,message)
    if(ierr/=0) error stop 'storage parameter insertion'
    call bucketsize()
  end subroutine setup

  function forward(x) result(y)
    real(wp), intent(in) :: x(:)
    real(wp) :: y(10)
    type(statev) :: s
    call XTRY_2_STR(x,s)
    y=fields(s)
  end function forward

  function fields(s) result(y)
    type(statev), intent(in) :: s
    real(wp) :: y(10)
    y=[s%WATR_1,s%TENS_1,s%FREE_1,s%TENS_1A,s%TENS_1B,s%WATR_2,s%TENS_2,s%FREE_2,s%FREE_2A,s%FREE_2B]
  end function fields

  subroutine compare(d,one,fd,kind,j,k)
    type(statev), intent(in) :: d,one
    real(wp), intent(in) :: fd(:)
    character(*), intent(in) :: kind
    integer, intent(in) :: j,k
    real(wp) :: a(10)
    a=fields(d)
    if(any(a/=fields(one))) error stop 'separate storage requests'
    if(d%WATR_1/=d%TENS_1+d%FREE_1.or.d%WATR_2/=d%TENS_2+d%FREE_2) error stop 'storage closure'
    if(.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(fd)).or.any(abs(a-fd)>1.e-10_wp))then
      print *,kind,' model, column, case',i,j,k
      print *,'analytic',a
      print *,'finite difference',fd
      error stop 'storage derivative'
    endif
    worst=max(worst,maxval(abs(a-fd)))
    checks=checks+size(a)
  end subroutine compare
end program soil_storage_unit
