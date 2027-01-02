! Independent complex-step check of saturated area and saturation excess runoff.
! Perturb primitive states and physical parameters independently. The reference
! reconstructs the sums itself and integrates the Weibull moment by quadrature.
program soil_runoff_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp,i4b
  use model_defn, only: SMODL,AMODL,CSTATE,NSTATE
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar
  use multiparam_types, only: par_id
  use multi_flux_types, only: fluxes
  use work_types, only: fuse_work
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use assign_stt_module, only: assign_stt
  use par_insert_module, only: put_parset
  use par_derive_module, only: par_derive,soilParIndex,nParSoil,soilParName
  use xtry_2_str_module, only: XTRY_2_STR
  use soil_partials_module, only: soilInputPartials,iPet,iEffPpt
  use qsatexcess_diff_module, only: qsatexcess_diff
  use weibull_reference, only: moment
  use smoothers, only: evap_eps,power_eps
  implicit none
  real(wp), parameter :: h=1.e-25_wp
  real(wp), parameter :: fill(*)=[0._wp,1.e-8_wp,.25_wp,.75_wp,1._wp-2._wp**(-20),1._wp,1.125_wp,8._wp]
  real(wp), parameter :: exponentVIC(*)=[.35_wp,1._wp,2.25_wp], maxArea(*)=[0._wp,.625_wp,1._wp]
  type(par_id) :: extra(nParSoil+3)
  integer(i4b) :: n,i,status,models,cases,entries,rejected,counts(3)
  real(wp) :: worst(4)
  extra%parname=[character(9) :: 'RFERR_MLT',soilParName(nParSoil:1:-1),'MBASE','TIMEDELAY']
  counts=0
  parMeta%RFERR_MLT%nprior=0
  models=0
  rejected=0
  cases=0
  entries=0
  worst=0._wp
  call uniquemodl(n)
  do i=1,n
    SMODL=AMODL(i)
    if(SMODL%iRFERR/=iopt_multiplc_e.or.SMODL%iINTRC/=iopt_no_intrcep.or. &
       SMODL%iSNOWM/=iopt_no_snowmod.or.SMODL%iQ_TDH/=iopt_no_routing) cycle
    call classifySoil(SMODL,status)
    if(status==soilRejected)then
      rejected=rejected+1
      cycle
    endif
    models=models+1
    select case(SMODL%iQSURF)
    case(iopt_arno_x_vic); counts(1)=counts(1)+1
    case(iopt_prms_varnt); counts(2)=counts(2)+1
    case(iopt_tmdl_param); counts(3)=counts(3)+1
    end select
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(extra)
  enddo
  if(models/=288.or.rejected/=108.or.cases/=models*2*2*size(fill)*size(maxArea)) error stop 'runoff coverage'
  if(any(counts/=96)) error stop "runoff model coverage"
  print '(a,i0,a,i0,a,i0,a,4es12.4)','soil_runoff_unit PASS models=',models,', cases=',cases, &
    ', partials=',entries,', max scaled errors (value,state,parameter,input)=',worst

contains

  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(fuse_work) :: w
    type(soilInputPartials) :: inputs
    integer(i4b) :: idx(nParSoil),ierr,r,k,t,j,col
    character(256) :: message
    real(wp) :: p(size(list)),x(NSTATE),rain,y(2),ds(2,NSTATE),dp(2,size(list)),di(2),u,v
    complex(wp) :: z(NSTATE+size(list)+2),trial(size(z)),ref(2)
    allocate(w%adj%df_dS(NSTATE),w%adj%df_dPar(size(list)))
    w%par%param_adjust%FRCHZNE=.375_wp
    w%par%param_adjust%FPRIMQB=.25_wp
    p=.5_wp
    where(list%parname=='MAXWATR_1') p=128
    where(list%parname=='MAXWATR_2') p=512
    where(list%parname=='FRCHZNE') p=.375_wp
    where(list%parname=='FPRIMQB') p=.25_wp
    call soilParIndex(list,idx,ierr,message)
    if(ierr/=0) error stop 'runoff parameter map'
    do r=1,size(maxArea)
      where(list%parname=='FRACTEN') p=.25_wp*r
      where(list%parname=='AXV_BEXP') p=exponentVIC(r)
      where(list%parname=='SAREAMAX') p=maxArea(r)
      where(list%parname=='LOGLAMB') p=3._wp+r
      where(list%parname=='QB_POWR') p=2*r
      call put_parset(p,list,w%par,ierr,message)
      if(ierr/=0) error stop 'runoff insertion'
      call par_derive(w%par,'differentiable',ierr,message)
      if(ierr/=0) error stop 'runoff setup'
      do k=1,size(fill)
        ! Binary fractions give exact ties. Above-capacity states exercise
        ! the explicit PRMS cap and TOPMODEL plateau as constitutive trials.
        u=min(1._wp,fill(k))
        v=fill(k)
        if(SMODL%iQSURF==iopt_prms_varnt) u=min(1.125_wp,fill(k))
        associate(c=>w%par%param_derive)
          do j=1,NSTATE
            select case(CSTATE(j)%iSNAME)
            case(iopt_WATR_1)
              x(j)=u*128
              if(SMODL%iQSURF==iopt_prms_varnt) x(j)=u*c%MAXTENS_1
            case(iopt_TENS_1); x(j)=u*c%MAXTENS_1
            case(iopt_TENS1A); x(j)=u*c%MAXTENS_1A
            case(iopt_TENS1B); x(j)=u*c%MAXTENS_1B
            case(iopt_FREE_1)
              x(j)=u*c%MAXFREE_1
              if(SMODL%iQSURF==iopt_prms_varnt) x(j)=.25_wp*c%MAXFREE_1
            case(iopt_WATR_2); x(j)=512*v
            case(iopt_TENS_2); x(j)=v*c%MAXTENS_2
            case(iopt_FREE2A); x(j)=v*c%MAXFREE_2A
            case(iopt_FREE2B); x(j)=v*c%MAXFREE_2B
            case default; error stop 'unexpected runoff state'
            end select
          enddo
          call XTRY_2_STR(x,w%step%state1,c)
        end associate
        do t=0,1
          rain=7.25_wp*t
          w%step%flux%EFF_PPT=rain
          associate(s=>w%adj%df_dS,a=>w%adj%df_dPar,q=>w%step%flux)
            call poison(s)
            call poison(a)
            call qsatexcess_diff(w)
            y=[q%SATAREA,q%QSURF]
            if(any(y<0._wp).or.y(1)>1.or.y(2)>rain) error stop 'runoff bounds'
            if(any(rows(s)/=42).or.any(rows(a)/=42)) error stop 'forward request'
            call qsatexcess_diff(w,.true.)
            if(any(rows(a)/=42)) error stop 'unexpected parameter write'
            ds=rows(s)
            call poison(s)
            call qsatexcess_diff(w,parIndex=idx)
            if(any(rows(s)/=42)) error stop 'unexpected state write'
            dp=rows(a)
            call poison(a)
            inputs%dQsurf=42
            call qsatexcess_diff(w,inputs=inputs)
            di=inputs%dQsurf
            if(any(rows(s)/=42).or.any(rows(a)/=42)) error stop 'input request'
            a%EFF_PPT=17
            call qsatexcess_diff(w,.true.,idx,inputs)
            if(any([q%SATAREA,q%QSURF]/=y).or.any(rows(s)/=ds).or.any(rows(a)/=dp).or. &
               any(di/=inputs%dQsurf).or.any(a%EFF_PPT/=17)) error stop 'joint runoff request'
            if(di(iEffPpt)/=y(1).or.di(iPet)/=0) error stop 'runoff inputs'
          end associate
          z=cmplx([x,p,rain,2._wp],0._wp,wp)
          call reference(list,z,ref)
          call compare(y,real(ref,wp),1,0)
          do j=1,size(z)
            trial=z
            trial(j)=trial(j)+cmplx(0._wp,h,wp)
            call reference(list,trial,ref)
            col=j-NSTATE
            if(col<=0)then
              call compare(ds(:,j),aimag(ref)/h,2,j)
            else if(col<=size(p))then
              call compare(dp(:,col),aimag(ref)/h,3,col)
            else
              col=col-size(p)
              call compare([0._wp,di(col)],aimag(ref)/h,4,col)
            endif
            entries=entries+merge(2,1,j<=NSTATE+size(p))
          enddo
          cases=cases+1
        enddo
      enddo
    enddo
  end subroutine check

  subroutine reference(list,z,y)
    type(par_id), intent(in) :: list(:)
    complex(wp), intent(in) :: z(:)
    complex(wp), intent(out) :: y(2)
    complex(wp) :: m1,m2,f,b,amax,mu,power,upper,free,lower,ratio,sp,sigma,crit
    real(wp), parameter :: tau=power_eps/log(2._wp)
    integer :: j
    do j=1,size(list)
      select case(list(j)%parname)
      case('MAXWATR_1'); m1=z(NSTATE+j)
      case('MAXWATR_2'); m2=z(NSTATE+j)
      case('FRACTEN'); f=z(NSTATE+j)
      case('AXV_BEXP'); b=z(NSTATE+j)
      case('SAREAMAX'); amax=z(NSTATE+j)
      case('LOGLAMB'); mu=z(NSTATE+j)
      case('QB_POWR'); power=z(NSTATE+j)
      end select
    enddo
    upper=0
    free=0
    lower=0
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_FREE_1); free=z(j)
      case(iopt_WATR_2,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B); lower=lower+z(j)
      case default; upper=upper+z(j)
      end select
    enddo
    select case(SMODL%iQSURF)
    case(iopt_arno_x_vic)
      ratio=1-(upper+free)/m1
      ! Above 40 softplus scales the correction is below working precision.
      sp=ratio
      if(real(ratio,wp)<40*tau) sp=tau*log(1+exp(ratio/tau))
      y(1)=1-ratio*exp((b-1)*log(sp))
    case(iopt_prms_varnt)
      ratio=upper/(m1*f)
      if(SMODL%iARCH1==iopt_onestate_1)then
        ratio=1-(1-ratio+sqrt((1-ratio)**2+evap_eps))/(1+sqrt(1+evap_eps))
      else if(real(ratio,wp)>1)then
        ! Continue the uncapped branch analytically at exact equality.
        ratio=1
      endif
      y(1)=amax*ratio
    case(iopt_tmdl_param)
      y(1)=0
      if(real(lower,wp)>0)then
        sigma=2*(mu-3)/sqrt(acos(-1._wp))
        crit=(power*log(moment(sigma,power)*m2/lower)-3)/sigma
        y(1)=1
        if(real(crit,wp)>0) y(1)=exp(-crit**2)
      endif
    end select
    y(2)=z(size(z)-1)*y(1)
  end subroutine reference

  subroutine poison(a)
    type(fluxes), intent(inout) :: a(:)
    a%SATAREA=42
    a%QSURF=42
  end subroutine poison

  function rows(a) result(y)
    type(fluxes), intent(in) :: a(:)
    real(wp) :: y(2,size(a))
    y(1,:)=a%SATAREA
    y(2,:)=a%QSURF
  end function rows

  subroutine compare(actual,target,group,col)
    real(wp), intent(in) :: actual(:),target(:)
    integer, intent(in) :: group,col
    real(wp) :: err
    err=maxval(abs(actual-target)/max(1._wp,abs(target)))
    if(.not.all(ieee_is_finite(actual)).or..not.all(ieee_is_finite(target)).or.err>2.e-11_wp)then
      print *,'model, case, group, column',i,cases+1,group,col
      print *,'actual',actual
      print *,'target',target
      error stop 'runoff comparison'
    endif
    worst(group)=max(worst(group),err)
  end subroutine compare
end program soil_runoff_unit
