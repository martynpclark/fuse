! Independent complex-step reference for all three percolation laws.
! Reconstruct storage, capacities and QBSAT from primitive coordinates.
program soil_percolation_unit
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
  use xtry_2_str_module, only: XTRY_2_STR
  use qpercolate_diff_module, only: qpercolate_diff
  use smoothers, only: power_eps
  implicit none
  real(wp), parameter :: h=1.e-25_wp
  real(wp), parameter :: upper(*)=[0._wp,2._wp**(-32),.015625_wp,.25_wp,.5_wp,.75_wp,.999_wp,1._wp]
  real(wp), parameter :: lower(*)=[0._wp,.375_wp,1._wp-2._wp**(-18),1._wp,1.001_wp]
  real(wp), parameter :: powers(*)=[.5_wp,1._wp,2.25_wp,1.5_wp], sac(*)=[1._wp,1.5_wp,3._wp,2._wp]
  real(wp), parameter :: fractions(*)=[.25_wp,.5_wp,.75_wp,.5_wp]
  type(par_id) :: extra(nParSoil+3)
  integer(i4b) :: n,i,status,models,cases,entries,rejected,counts(3)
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
    select case(SMODL%iQPERC)
    case(iopt_perc_w2sat); counts(1)=counts(1)+1
    case(iopt_perc_f2sat); counts(2)=counts(2)+1
    case(iopt_perc_lower); counts(3)=counts(3)+1
    end select
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(extra)
  enddo
  if(models/=288.or.rejected/=108.or.cases/=models*2*size(upper)*size(lower)*size(sac)) error stop 'percolation coverage'
  if(any(counts/=[60,168,60])) error stop "percolation model coverage"
  print '(a,i0,a,i0,a,i0,a,3es12.4)','soil_percolation_unit PASS models=',models,', cases=',cases, &
    ', partials=',entries,', max scaled errors (value,state,parameter)=',worst

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(fuse_work) :: w
    integer(i4b) :: idx(nParSoil),ierr,r,k,t,j,col
    character(256) :: message
    real(wp) :: p(size(list)),x(NSTATE),y,ds(NSTATE),dp(size(list)),dc(size(list),nSoilCap)
    real(wp) :: dPow(size(list)),dq0(size(list)),u,v
    complex(wp) :: z(NSTATE+size(list)),trial(size(z))
    allocate(w%adj%df_dS(NSTATE),w%adj%df_dPar(size(list)))
    w%par%param_adjust%FRCHZNE=.375_wp
    w%par%param_adjust%FPRIMQB=.25_wp
    p=.5_wp
    where(list%parname=='MAXWATR_1') p=128
    where(list%parname=='MAXWATR_2') p=512
    where(list%parname=='FRCHZNE') p=.375_wp
    where(list%parname=='FPRIMQB') p=.25_wp
    where(list%parname=='LOGLAMB') p=5
    where(list%parname=='QB_POWR') p=3
    do r=1,size(sac)
      where(list%parname=='FRACTEN') p=fractions(r)
      where(list%parname=='PERCEXP') p=powers(r)
      where(list%parname=='SACPEXP') p=sac(r)
      where(list%parname=='SACPMLT') p=merge(0._wp,3.5_wp,r==3)
      where(list%parname=='PERCRTE'.or.list%parname=='BASERTE') p=merge(0._wp,5._wp,r==4)
      where(list%parname=='QBRATE_2A') p=merge(0._wp,.03125_wp,r==4)
      where(list%parname=='QBRATE_2B') p=merge(0._wp,merge(.03125_wp,.125_wp,r==2),r==4)
      call put_parset(p,list,w%par,ierr,message)
      if(ierr/=0) error stop 'percolation insertion'
      call par_derive(w%par,'differentiable',ierr,message)
      if(ierr/=0) error stop 'percolation setup'
      call soilReferenceDeriv(w%par,list,idx,dc,dPow,dq0,ierr,message)
      if(ierr/=0) error stop 'percolation derivatives'
      do k=1,size(upper)
        u=upper(k)
        do t=1,size(lower)
          v=lower(t)
          associate(c=>w%par%param_derive)
            do j=1,NSTATE
              select case(CSTATE(j)%iSNAME)
              case(iopt_WATR_1); x(j)=128*u
              case(iopt_TENS_1); x(j)=.5_wp*c%MAXTENS_1
              case(iopt_TENS1A); x(j)=.25_wp*c%MAXTENS_1A
              case(iopt_TENS1B); x(j)=.75_wp*c%MAXTENS_1B
              case(iopt_FREE_1); x(j)=u*c%MAXFREE_1
              case(iopt_WATR_2); x(j)=512*v
              case(iopt_TENS_2); x(j)=v*c%MAXTENS_2
              case(iopt_FREE2A); x(j)=v*c%MAXFREE_2A
              case(iopt_FREE2B); x(j)=v*c%MAXFREE_2B
              case default; error stop 'unexpected percolation state'
              end select
            enddo
            call XTRY_2_STR(x,w%step%state1,c)
          end associate
          associate(s=>w%adj%df_dS,a=>w%adj%df_dPar,q=>w%step%flux)
            s%QPERC_12=42
            a%QPERC_12=42
            s%QBASE_2=17
            a%QBASE_2=17
            call qpercolate_diff(w)
            y=q%QPERC_12
            if(any(s%QPERC_12/=42).or.any(a%QPERC_12/=42)) error stop 'forward request'
            call qpercolate_diff(w,.true.)
            if(any(a%QPERC_12/=42).or.q%QPERC_12/=y) error stop 'state request'
            ds=s%QPERC_12
            s%QPERC_12=42
            call qpercolate_diff(w,.false.,idx,dc,dq0)
            if(any(s%QPERC_12/=42).or.q%QPERC_12/=y) error stop 'parameter request'
            dp=a%QPERC_12
            a%QPERC_12=42
            call qpercolate_diff(w,.true.,idx,dc,dq0)
            if(q%QPERC_12/=y.or.any(s%QPERC_12/=ds).or.any(a%QPERC_12/=dp)) error stop 'joint request'
            if(any(s%QBASE_2/=17).or.any(a%QBASE_2/=17)) error stop 'unrelated flux changed'
          end associate
          z=cmplx([x,p],0._wp,wp)
          call compare(y,real(reference(list,z),wp),1,0)
          do j=1,size(z)
            trial=z
            trial(j)=trial(j)+cmplx(0._wp,h,wp)
            col=j-NSTATE
            if(col<=0)then
              call compare(ds(j),aimag(reference(list,trial))/h,2,j)
            else
              call compare(dp(col),aimag(reference(list,trial))/h,3,col)
            endif
            entries=entries+1
          enddo
          cases=cases+1
        enddo
      enddo
    enddo
  end subroutine check

  function reference(list,z) result(q)
    type(par_id), intent(in) :: list(:)
    complex(wp), intent(in) :: z(:)
    complex(wp) :: m1,m2,f,rate,exponent,mult,base,primary,ka,kb,s1,s2,free,cap,ratio,sp,demand,q
    real(wp), parameter :: tau=power_eps/log(2._wp)
    integer :: j
    do j=1,size(list)
      select case(list(j)%parname)
      case('MAXWATR_1'); m1=z(NSTATE+j)
      case('MAXWATR_2'); m2=z(NSTATE+j)
      case('FRACTEN'); f=z(NSTATE+j)
      case('PERCRTE'); rate=z(NSTATE+j)
      case('PERCEXP')
        if(SMODL%iQPERC/=iopt_perc_lower) exponent=z(NSTATE+j)
      case('SACPEXP')
        if(SMODL%iQPERC==iopt_perc_lower) exponent=z(NSTATE+j)
      case('SACPMLT'); mult=z(NSTATE+j)
      case('BASERTE'); base=z(NSTATE+j)
      case('FPRIMQB'); primary=z(NSTATE+j)
      case('QBRATE_2A'); ka=z(NSTATE+j)
      case('QBRATE_2B'); kb=z(NSTATE+j)
      end select
    enddo
    s1=0
    s2=0
    free=0
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_WATR_1)
        s1=z(j)
        if(real(s1,wp)>real(m1*f,wp)) free=s1-m1*f
      case(iopt_FREE_1)
        free=z(j)
      case(iopt_WATR_2,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B)
        s2=s2+z(j)
      end select
    enddo
    cap=m1*(1-f)
    select case(SMODL%iQPERC)
    case(iopt_perc_w2sat)
      ratio=s1/m1
      sp=ratio
      if(real(ratio,wp)<40*tau) sp=tau*log(1+exp(ratio/tau))
      q=rate*ratio*exp((exponent-1)*log(sp))
    case(iopt_perc_f2sat)
      ratio=(cap+free-sqrt((cap-free)**2+1.e-4_wp))/(2*cap)
      q=0
      if(real(ratio,wp)>0) q=rate*exp(exponent*log(ratio))
    case(iopt_perc_lower)
      if(SMODL%iARCH2==iopt_tens2pll_2) base=(ka*primary+kb*(1-primary))*m2*(1-f)
      ratio=1-s2/m2
      demand=1
      if(real(ratio,wp)>0)then
        demand=1+mult*exp(exponent*log(ratio))
      else if(real(ratio,wp)==0.and.real(exponent,wp)==1)then
        ! Continue the linear law from below saturation. At zero deficit
        ! varying the exponent alone leaves demand unchanged.
        demand=1+mult*ratio
      endif
      q=base*demand*free/cap
    case default
      error stop 'unknown percolation reference'
    end select
  end function reference

  subroutine compare(actual,target,group,col)
    real(wp), intent(in) :: actual,target
    integer, intent(in) :: group,col
    real(wp) :: err
    err=abs(actual-target)/max(1._wp,abs(target))
    if(.not.ieee_is_finite(actual).or..not.ieee_is_finite(target).or.err>2.e-11_wp)then
      print *,'model, case, group, column',i,cases+1,group,col
      print *,'actual, target',actual,target
      error stop 'percolation comparison'
    endif
    worst(group)=max(worst(group),err)
  end subroutine compare
end program soil_percolation_unit
