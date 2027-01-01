! Manufactured two-store experiments. Rates are in mm/day and amounts in mm.
program soil_overflow_unit
  use nrtype, only: wp
  use model_defn, only: SMODL
  use model_defnames
  use multiparam, only: MPARAM, DPARAM
  use work_types, only: fuse_work
  use multi_flux_types, only: FLUXES
  use info_types, only: differentiable_solver_config
  use assign_stt_module, only: assign_stt
  use par_derive_module, only: par_derive
  use soil_evaluate_module, only: evaluate_soil
  use soil_integration_module, only: soil_result, soil_converged
  use implicit_solve_module, only: solve_refined_trial
#ifdef FUSE_HAS_CVODES
  use cvodes_soil_module, only: solve_cvodes_trial
#endif
  implicit none
  integer, parameter :: runoff(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  character(8), parameter :: names(*)=[character(8) :: 'VIC','PRMS','TOPMODEL']
  real(wp), parameter :: tol=1.e-7_wp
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
  type(differentiable_solver_config) :: solver
  real(wp) :: x(2),total(3),worst,overflow
  integer :: i,j,interval,rejected
  character(24) :: experiment

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  allocate(work%adj%df_dS(2),work%num%x0(2))
  work%adj%df_dS=zero_flux
  work%step%flux=zero_flux
  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRACTEN=.5_wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%AXV_BEXP=1._wp
  MPARAM%SAREAMAX=.4_wp
  MPARAM%PERCEXP=1._wp
  MPARAM%LOGLAMB=5._wp
  MPARAM%QB_POWR=2._wp
  MPARAM%TISHAPE=2._wp
  solver%err_iter_func=1.e-22_wp
  solver%cvodes_rtol=1.e-11_wp
  solver%cvodes_atol=1.e-12_wp
  solver%cvodes_qatol=1.e-12_wp

  do i=1,size(runoff)
    SMODL%iQSURF=runoff(i)
    SMODL%iQBSAT=iopt_topmodel_q
    MPARAM%BASERTE=500._wp
    do j=1,2
      call derive(10._wp)
      call experiments('implicit_euler')
#ifdef FUSE_HAS_CVODES
      call experiments('cvodes')
#endif
      ! Repeat with an equivalent directly specified baseflow rate.
      SMODL%iQBSAT=iopt_direct_qbs
      MPARAM%BASERTE=DPARAM%QBSAT
    enddo
  enddo
  print '(a)','soil_overflow_unit PASS'

contains

  subroutine experiments(backend)
    character(*), intent(in) :: backend
    integer :: k
    solver%backend=backend
    worst=0
    rejected=0
    call start('onset',190._wp,200._wp)
    call instantaneous(100._wp,0._wp)
    call start('below threshold',100._wp,200._wp)
    do k=1,5
      call advance(5._wp,0._wp,1._wp)
      call require(x(1)<=125.and.overflow==0,'overflow below threshold')
    enddo

    call start('filling',180._wp,200._wp)
    do k=1,216
      call advance(merge(200._wp,0._wp,k>24.and.k<=96),0._wp,1._wp/24)
      if(k==96) call checkStorm()
    enddo
    call require(x(1)<190,'recession')
    call start('at capacity',200._wp,200._wp)
    call instantaneous(500._wp,1._wp)
    do k=1,5
      call advance(merge(500._wp,0._wp,k<=2),0._wp,1._wp)
      if(k==2) call checkStorm()
    enddo
    call groundwater()
    call repeatedStorms(1._wp,1._wp)
    call repeatedStorms(.35_wp,1.5_wp)
    MPARAM%AXV_BEXP=1._wp
    MPARAM%PERCEXP=1._wp
    call equilibrium()
    print '(a,1x,a,1x,a,a,es10.3,a,i0)',trim(names(i)),merge('derived','direct ',j==1),backend, &
      ' max balance residual (mm) ',worst,' rejected ',rejected
  end subroutine experiments

  subroutine repeatedStorms(b,c)
    real(wp), intent(in) :: b,c
    real(wp), parameter :: storm(*)=[0,20,100,500,200,0,0,0,0,0]
    integer :: k,cycle,part
    MPARAM%AXV_BEXP=b
    MPARAM%PERCEXP=c
    call derive(10._wp)
    call start('repeated storms',180._wp,200._wp)
    do cycle=1,3
      overflow=0
      do k=1,size(storm)
        do part=1,24
          call advance(storm(k),5._wp,1._wp/24)
        enddo
        if(k==5) call checkStorm()
      enddo
      call require(x(1)<190,'no drainage between storms')
    enddo
  end subroutine repeatedStorms

  subroutine checkStorm()
    if(SMODL%iQSURF==iopt_arno_x_vic)return
    call require(x(1)>190.and.overflow>0,'storm did not activate overflow')
  end subroutine checkStorm

  subroutine groundwater()
    real(wp), parameter :: ratio(*)=[0._wp,.01_wp,.1_wp,.5_wp,1._wp,2._wp,5._wp]
    real(wp) :: sat,ref,previous,levels(10)
    integer :: k
    sat=DPARAM%POWLAMB*exp(-1.5_wp)
    levels=[ratio(:6),sat*.999_wp,sat,sat*1.001_wp,ratio(7)]
    if(SMODL%iQSURF/=iopt_tmdl_param)levels(7:9)=[2.5_wp,3._wp,4._wp]
    previous=0
    do k=1,size(levels)
      call start('groundwater',195._wp,400*levels(k))
      call instantaneous(100._wp,.5_wp)
      call advance(100._wp,0._wp,1._wp/24)
      if(k==1)ref=x(1)
      if(SMODL%iQSURF==iopt_tmdl_param)then
        if(k>1)call require(x(1)<=previous+tol,'groundwater response')
        previous=x(1)
      else
        call require(abs(x(1)-ref)<tol,'unexpected groundwater coupling')
      endif
    enddo
  end subroutine groundwater

  subroutine equilibrium()
    ! Reduce drainage so the equilibrium groundwater level leaves TOPMODEL partially saturated.
    real(wp), parameter :: weight(*)=[.103515625_wp,.5_wp,.896484375_wp]
    real(wp) :: initial(2),q,w,a,p,expected(4),amount(4),cumulative(4)
    integer :: k,day
    call derive(1._wp)
    do k=1,3
      q=(190+2.5_wp*k)/200
      call start('equilibrium',200*q,400*sqrt(q/DPARAM%QBSAT))
      initial=x
      a=area()
      w=merge(0._wp,weight(k),SMODL%iQSURF==iopt_arno_x_vic)
      p=q/((1-w)*(1-a))
      expected=[a*p,w*(1-a)*p,q,q]
      call instantaneous(p,w)
      cumulative=0
      do day=1,30
        call advance(p,0._wp,1._wp,amount)
        cumulative=cumulative+amount
        call require(maxval(abs(x-initial))<1.e-8_wp,'equilibrium drift')
        call require(maxval(abs(cumulative-day*expected))<tol,'equilibrium flux amounts')
      enddo
    enddo
    call derive(10._wp)
  end subroutine equilibrium

  ! Independent area formulas for the prescribed linear VIC and n=2 Weibull cases.
  real(wp) function area()
    real(wp) :: z,sigma
    select case(SMODL%iQSURF)
    case(iopt_arno_x_vic)
      area=x(1)/200
    case(iopt_prms_varnt)
      z=x(1)/100
      area=.8_wp*z/(z+sqrt(1.000004_wp)+sqrt((1-z)**2+4.e-6_wp))
    case(iopt_tmdl_param)
      area=0
      if(x(2)==0)return
      sigma=4/sqrt(acos(-1._wp))
      z=max(0._wp,2*log(DPARAM%POWLAMB*400/x(2))-3)/sigma
      area=exp(-z*z)
    end select
  end function area

  subroutine instantaneous(p,weight)
    real(wp), intent(in) :: p,weight
    real(wp) :: f(2),qs,of
    work%step%flux%eff_ppt=p
    work%step%force%pet=0
    call evaluate_soil(work,x,f)
    qs=p*area()
    of=merge(0._wp,weight*(p-qs),SMODL%iQSURF==iopt_arno_x_vic)
    call require(abs(work%step%flux%qsurf-qs)<1.e-10_wp,'instantaneous runoff')
    call require(abs(work%step%flux%oflow_1-of)<1.e-10_wp,'instantaneous overflow')
    call require(abs(f(1)-(p-qs-of-MPARAM%PERCRTE*x(1)/200))<1.e-10_wp,'upper tendency')
  end subroutine instantaneous

  subroutine advance(p,pet,dt,amount)
    real(wp), intent(in) :: p,pet,dt
    real(wp), optional, intent(out) :: amount(4)
    type(soil_result) :: result
    real(wp) :: old(2),r(3),v(4)
    interval=interval+1
    old=x
    work%step%flux%eff_ppt=p
    work%step%force%pet=pet
    select case(solver%backend)
    case('implicit_euler')
      solver%euler_substeps=nint(24*dt)
      call solve_refined_trial(work,solver,dt,x,result)
#ifdef FUSE_HAS_CVODES
    case('cvodes')
      work%num%x0=x
      call solve_cvodes_trial(work,solver,dt,result)
#endif
    end select
    call require(result%status==soil_converged,'solver failure or fallback: '//trim(result%message))
    rejected=rejected+result%stats%rejected
    x=[result%state1%watr_1,result%state1%watr_2]
    call require(all(x>=0).and.x(1)<=200,'storage bounds')
    call require(result%flux%satarea>=0.and.result%flux%satarea<=1,'area bounds')
    associate(a=>result%amount)
      v=[a%qsurf,a%oflow_1,a%qperc_12,a%qbase_2]
      if(present(amount))amount=v
      call require(all(v>=-tol).and.sum(v(:2))<=p*dt+tol,'flux bounds')
      call require(abs(a%eff_ppt-p*dt)<tol.and.a%evap_1>=-tol.and.a%evap_1<=pet*dt+tol,'forcing')
      if(SMODL%iQSURF==iopt_arno_x_vic.or.p==0)call require(a%oflow_1==0,'unexpected overflow')
      overflow=overflow+a%oflow_1
      r(1)=x(1)-old(1)-p*dt+a%qsurf+a%oflow_1+a%evap_1+a%qperc_12
      r(2)=x(2)-old(2)-a%qperc_12+a%qbase_2
      r(3)=r(1)+r(2)
    end associate
    total=total+r
    worst=max(worst,maxval(abs(r)),maxval(abs(total)))
    call require(all(abs(r)<tol).and.all(abs(total)<tol),'interval or cumulative balance')
  end subroutine advance

  subroutine start(label,s1,s2)
    character(*), intent(in) :: label
    real(wp), intent(in) :: s1,s2
    experiment=label
    interval=0
    x=[s1,s2]
    total=0
    overflow=0
  end subroutine start

  subroutine derive(rate)
    real(wp), intent(in) :: rate
    integer :: ierr
    character(256) :: message
    MPARAM%PERCRTE=rate
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0)error stop trim(message)
  end subroutine derive

  subroutine require(ok,reason)
    logical, intent(in) :: ok
    character(*), intent(in) :: reason
    if(ok)return
    print *,names(i),SMODL%iQBSAT,solver%backend,experiment,interval,x,total
    error stop reason
  end subroutine require
end program soil_overflow_unit
