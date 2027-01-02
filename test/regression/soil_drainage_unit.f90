! Independent complex-step check of primary, secondary and total drainage.
! Use numerical quadrature for the topography-derived reference rate.
program soil_drainage_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp,i4b
  use model_defn, only: SMODL,AMODL,CSTATE,NSTATE
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use assign_stt_module, only: assign_stt
  use par_insert_module, only: put_parset
  use par_derive_module, only: par_derive,soilReferenceDeriv,nParSoil,soilParName,nSoilCap
  use par_derive_module, only: iBaseRte,iMaxWatr2
  use xtry_2_str_module, only: XTRY_2_STR
  use q_baseflow_diff_module, only: q_baseflow_diff
  use multi_flux_types, only: fluxes
  use weibull_reference, only: moment
  use smoothers, only: power_eps
  implicit none
  real(wp), parameter :: h=1.e-25_wp
  real(wp), parameter :: fill(*)=[0._wp,1.e-10_wp,power_eps,.125_wp,.5_wp,.999_wp,1._wp,1.5_wp,3._wp]
  real(wp), parameter :: powers(*)=[1._wp,1.5_wp,3._wp,5._wp]
  real(wp), parameter :: ratesA(*)=[0._wp,.03125_wp,.0625_wp,.125_wp]
  real(wp), parameter :: ratesB(*)=[.125_wp,0._wp,.0625_wp,.015625_wp]
  type(par_id) :: extra(nParSoil+3)
  integer(i4b) :: n,i,status,models,cases,entries,rejected,counts(5)
  real(wp) :: worst(3)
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
    select case(SMODL%iARCH2)
    case(iopt_tens2pll_2); counts(1)=counts(1)+1
    case(iopt_unlimfrc_2); counts(2)=counts(2)+1
    case(iopt_fixedsiz_2); counts(3)=counts(3)+1
    case(iopt_unlimpow_2)
      if(SMODL%iQBSAT==iopt_direct_qbs)then
        counts(4)=counts(4)+1
      else
        counts(5)=counts(5)+1
      endif
    end select
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(extra)
  enddo
  if(models/=288.or.rejected/=108.or.cases/=models*2*size(fill)*2*size(powers)) error stop 'drainage coverage'
  if(any(counts/=[60,48,84,48,48])) error stop "drainage model coverage"
  print '(a,i0,a,i0,a,i0,a,3es12.4)','soil_drainage_unit PASS models=',models,', cases=',cases, &
    ', partials=',entries,', max scaled errors (value,state,parameter)=',worst

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(fuse_work) :: w
    integer(i4b) :: idx(nParSoil),ierr,r,k,t,j,col
    character(256) :: message
    real(wp) :: p(size(list)),x(NSTATE),y(3),ds(3,NSTATE),dp(3,size(list)),dc(size(list),nSoilCap)
    real(wp) :: dPow(size(list)),dq0(size(list)),u,v
    complex(wp) :: target(3)
    complex(wp) :: z(NSTATE+size(list)),trial(size(z))
    allocate(w%adj%df_dS(NSTATE),w%adj%df_dPar(size(list)))
    w%par%param_adjust%FRCHZNE=.375_wp
    w%par%param_adjust%FPRIMQB=.25_wp
    p=.5_wp
    where(list%parname=='MAXWATR_1') p=128
    where(list%parname=='MAXWATR_2') p=512
    where(list%parname=='FRCHZNE') p=.375_wp
    where(list%parname=='FPRIMQB') p=.25_wp
    do r=1,size(powers)
      where(list%parname=='QB_POWR') p=powers(r)
      where(list%parname=='LOGLAMB') p=3.5_wp+r
      where(list%parname=='FRACTEN') p=.125_wp*r
      where(list%parname=='FPRIMQB') p=.125_wp*(r+1)
      do t=0,1
        where(list%parname=='BASERTE') p=4.25_wp*t
        where(list%parname=='QB_PRMS') p=.0625_wp*t
        where(list%parname=='QBRATE_2A') p=ratesA(r)*t
        where(list%parname=='QBRATE_2B') p=ratesB(r)*t
        call put_parset(p,list,w%par,ierr,message)
        if(ierr/=0) error stop 'drainage insertion'
        call par_derive(w%par,'differentiable',ierr,message)
        if(ierr/=0) error stop 'drainage setup'
        call soilReferenceDeriv(w%par,list,idx,dc,dPow,dq0,ierr,message)
        if(ierr/=0) error stop 'drainage derivatives'
        do k=1,size(fill)
          u=fill(k)
          v=fill(size(fill)+1-k)
          associate(c=>w%par%param_derive)
            do j=1,NSTATE
              select case(CSTATE(j)%iSNAME)
              case(iopt_WATR_1); x(j)=64
              case(iopt_TENS_1); x(j)=.5_wp*c%MAXTENS_1
              case(iopt_TENS1A); x(j)=.25_wp*c%MAXTENS_1A
              case(iopt_TENS1B); x(j)=.75_wp*c%MAXTENS_1B
              case(iopt_FREE_1); x(j)=.5_wp*c%MAXFREE_1
              case(iopt_WATR_2); x(j)=512*u
                if(SMODL%iARCH2==iopt_fixedsiz_2) x(j)=512*min(u,1._wp)
              case(iopt_TENS_2); x(j)=.5_wp*c%MAXTENS_2
              case(iopt_FREE2A); x(j)=min(u,1._wp)*c%MAXFREE_2A
              case(iopt_FREE2B); x(j)=min(v,1._wp)*c%MAXFREE_2B
              case default; error stop 'unexpected drainage state'
              end select
            enddo
            call XTRY_2_STR(x,w%step%state1,c)
          end associate
          associate(s=>w%adj%df_dS,a=>w%adj%df_dPar,q=>w%step%flux)
            call poison(s)
            call poison(a)
            s%QPERC_12=17
            a%QPERC_12=17
            q%QBASE_2A=42
            q%QBASE_2B=42
            call q_baseflow_diff(w)
            y=row(q)
            if(any(rows(s)/=42).or.any(rows(a)/=42)) error stop 'forward request'
            call q_baseflow_diff(w,.true.)
            if(any(rows(a)/=42).or.any(row(q)/=y)) error stop 'state request'
            ds=rows(s)
            call poison(s)
            call q_baseflow_diff(w,.false.,idx,dq0)
            if(any(rows(s)/=42).or.any(row(q)/=y)) error stop 'parameter request'
            dp=rows(a)
            call poison(a)
            call q_baseflow_diff(w,.true.,idx,dq0)
            if(any(row(q)/=y).or.any(rows(s)/=ds).or.any(rows(a)/=dp)) error stop 'joint drainage request'
            if(any(s%QPERC_12/=17).or.any(a%QPERC_12/=17)) error stop 'unrelated flux changed'
          end associate
          if(SMODL%iARCH2==iopt_tens2pll_2)then
            if(y(3)/=y(1)+y(2).or.any(ds(3,:)/=ds(1,:)+ds(2,:)).or. &
               any(dp(3,:)/=dp(1,:)+dp(2,:))) error stop 'parallel drainage closure'
          else
            if(any(y(1:2)/=0).or.any(ds(1:2,:)/=0).or.any(dp(1:2,:)/=0)) error stop 'unused reservoirs'
          endif
          ! Transform the n=1 direct rate back to k=q0/Sref. At fixed k,
          ! the direct and implicit storage-scale terms must cancel.
          if(powers(r)==1._wp.and.(SMODL%iARCH2==iopt_fixedsiz_2.or. &
             (SMODL%iARCH2==iopt_unlimpow_2.and.SMODL%iQBSAT==iopt_direct_qbs)))then
            associate(m=>w%par%param_adjust%MAXWATR_2,b=>w%par%param_adjust%BASERTE, &
                      water=>w%step%state1%WATR_2)
              call compare([y(3),m*dp(3,idx(iBaseRte)),dp(3,idx(iMaxWatr2))+b/m*dp(3,idx(iBaseRte))], &
                           [b/m*water,water,0._wp],3,0)
            end associate
          endif
          z=cmplx([x,p],0._wp,wp)
          target=reference(list,z)
          call compare(y,real(target,wp),1,0)
          do j=1,size(z)
            trial=z
            trial(j)=trial(j)+cmplx(0._wp,h,wp)
            target=reference(list,trial)
            col=j-NSTATE
            if(col<=0)then
              call compare(ds(:,j),aimag(target)/h,2,j)
            else
              call compare(dp(:,col),aimag(target)/h,3,col)
            endif
            entries=entries+3
          enddo
          cases=cases+1
        enddo
      enddo
    enddo
  end subroutine check

  function reference(list,z) result(q)
    type(par_id), intent(in) :: list(:)
    complex(wp), intent(in) :: z(:)
    complex(wp) :: q(3),w,wa,wb,ka,kb,k,m,base,power,mu,sigma,x,sp
    real(wp), parameter :: tau=power_eps/log(2._wp)
    integer :: j
    do j=1,size(list)
      select case(list(j)%parname)
      case('MAXWATR_2'); m=z(NSTATE+j)
      case('BASERTE'); base=z(NSTATE+j)
      case('QB_POWR'); power=z(NSTATE+j)
      case('LOGLAMB'); mu=z(NSTATE+j)
      case('QB_PRMS'); k=z(NSTATE+j)
      case('QBRATE_2A'); ka=z(NSTATE+j)
      case('QBRATE_2B'); kb=z(NSTATE+j)
      end select
    enddo
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_FREE2A); wa=z(j)
      case(iopt_FREE2B); wb=z(j)
      case(iopt_WATR_2); w=z(j)
      end select
    enddo
    q=0
    select case(SMODL%iARCH2)
    case(iopt_tens2pll_2)
      q(1)=ka*wa
      q(2)=kb*wb
      q(3)=ka*wa+kb*wb
    case(iopt_unlimfrc_2)
      q(3)=k*w
    case(iopt_fixedsiz_2)
      if(real(w,wp)>0)then
        q(3)=base*exp(power*log(w/m))
      else if(real(power,wp)==1)then
        ! Right derivative at zero for a linear reservoir. At larger
        ! exponents the dry flux and all first partials vanish.
        q(3)=base*w/m
      endif
    case(iopt_unlimpow_2)
      if(SMODL%iQBSAT==iopt_topmodel_q)then
        sigma=2*(mu-3)/sqrt(acos(-1._wp))
        base=base*m/(1000*power*exp(power*log(moment(sigma,power))))
      endif
      x=w/m
      ! Above 40 softplus scales the correction is below working precision.
      sp=x
      if(real(x,wp)<40*tau) sp=tau*log(1+exp(x/tau))
      q(3)=base*x*exp((power-1)*log(sp))
    case default
      error stop 'unexpected groundwater architecture'
    end select
  end function reference

  subroutine poison(a)
    type(fluxes), intent(inout) :: a(:)
    a%QBASE_2A=42
    a%QBASE_2B=42
    a%QBASE_2=42
  end subroutine poison

  function row(a) result(y)
    type(fluxes), intent(in) :: a
    real(wp) :: y(3)
    y=[a%QBASE_2A,a%QBASE_2B,a%QBASE_2]
  end function row

  function rows(a) result(y)
    type(fluxes), intent(in) :: a(:)
    real(wp) :: y(3,size(a))
    y(1,:)=a%QBASE_2A
    y(2,:)=a%QBASE_2B
    y(3,:)=a%QBASE_2
  end function rows

  subroutine compare(actual,target,group,col)
    real(wp), intent(in) :: actual(:),target(:)
    integer, intent(in) :: group,col
    real(wp) :: err
    err=maxval(abs(actual-target)/max(1._wp,abs(target)))
    ! A regularized dry slope can be orders of magnitude below the
    ! absolute tolerance. Check nonzero state slopes on their own scale.
    if(group==2.and.target(3)/=0._wp)then
      if(abs(actual(3)-target(3))>2.e-11_wp*abs(target(3))) error stop 'relative drainage slope'
    endif
    if(.not.all(ieee_is_finite(actual)).or..not.all(ieee_is_finite(target)).or.err>2.e-11_wp)then
      print *,'model, case, group, column',i,cases+1,group,col
      print *,'actual',actual
      print *,'target',target
      error stop 'drainage comparison'
    endif
    worst(group)=max(worst(group),err)
  end subroutine compare
end program soil_drainage_unit
