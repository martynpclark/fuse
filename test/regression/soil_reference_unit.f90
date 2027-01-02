! Independent checks at fixed total groundwater storage and effective precipitation.
program soil_reference_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL,AMODL,nState
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar,MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use assign_stt_module, only: assign_stt
  use par_insert_module, only: put_parset
  use par_derive_module
  use soil_partials_module, only: prepareSoilPartials,soilParPartials
  use qsatexcess_diff_module, only: qsatexcess_diff
  use weibull_reference, only: moment
  implicit none
  real(wp), parameter :: h=1.e-20_wp, rain=23._wp
  ! MAXWATR_2, FRACTEN, FPRIMQB, QBRATE_2A/B, QB_PRMS, BASERTE, LOGLAMB, QB_POWR, WATR_2.
  real(wp), parameter :: sets(10,7)=reshape([ &
    400._wp,.45_wp,.62_wp,.03_wp,.14_wp,.02_wp,4._wp,5._wp,2._wp,320._wp, &
    250._wp,.31_wp,.13_wp,.17_wp,.01_wp,.15_wp,8._wp,7._wp,5._wp,220._wp, &
    500._wp,.62_wp,.42_wp,.07_wp,.07_wp,.25_wp,7._wp,3.2_wp,1._wp,480._wp, &
    400._wp,.40_wp,.81_wp,0._wp,0._wp,0._wp,0._wp,4._wp,1.2_wp,0._wp, &
    640._wp,.38_wp,0._wp,0._wp,.08_wp,.05_wp,6._wp,6._wp,1.5_wp,400._wp, &
    320._wp,.12_wp,1._wp,.14_wp,0._wp,.01_wp,3._wp,3.5_wp,3._wp,290._wp, &
    ! One representable step apart: a small, nonzero split derivative must survive.
    500._wp,.62_wp,.42_wp,nearest(.07_wp,1._wp),.07_wp,.25_wp,7._wp,3.2_wp,1._wp,480._wp],[10,7])
  character(9), parameter :: fields(*)=[character(9) :: 'MAXWATR_2','FRACTEN','FPRIMQB','QBRATE_2A', &
    'QBRATE_2B','QB_PRMS','BASERTE','LOGLAMB','QB_POWR']
  type(par_id) :: extra(nParSoil+4)
  type(fuse_work) :: work
  integer(i4b) :: i,k,n,status,ierr,idx(nParSoil),models,rejected,cases,partials,runoff
  real(wp) :: worst(4),badCap(size(extra),nSoilCap),badPow(size(extra)),badQ(size(extra))
  character(256) :: message
  logical :: useTI,area

  extra%parname=[character(9) :: 'RFERR_MLT','MBASE',soilParName(nParSoil:1:-1),'TIMEDELAY','TISHAPE']
  parMeta%RFERR_MLT%nprior=0
  models=0
  rejected=0
  cases=0
  partials=0
  runoff=0
  worst=0
  call uniquemodl(n)
  do i=1,n
    SMODL=AMODL(i)
    if(SMODL%iRFERR/=iopt_multiplc_e.or.SMODL%iINTRC/=iopt_no_intrcep.or. &
       SMODL%iSNOWM/=iopt_no_snowmod.or.SMODL%iQ_TDH/=iopt_no_routing) cycle
    call classifySoil(SMODL,status)
    if(status==soilRejected)then
      call soilReferenceDeriv(work%par,extra,idx,badCap,badPow,badQ,ierr,message)
      if(ierr==0.or.any(idx/=0).or.any(badPow/=0).or.any(badQ/=0)) error stop 'invalid model'
      rejected=rejected+1
      cycle
    endif
    call assign_par('differentiable')
    call assign_stt()
    area=SMODL%iQSURF==iopt_tmdl_param
    useTI=area.or.(SMODL%iARCH2==iopt_unlimpow_2.and.SMODL%iQBSAT==iopt_topmodel_q)
    models=models+1
    if(area) runoff=runoff+1
    do k=1,size(sets,2)
      call check(lParam(:numPar))
      call check(extra)
    enddo
  enddo
  if(models/=288.or.rejected/=108.or.runoff/=96.or.cases/=2*models*size(sets,2)) error stop 'model coverage'
  print '(a,i0,a,i0,a,i0,a,4es12.4)','soil_reference_unit PASS models=',models,', cases=',cases, &
    ', partials=',partials,', worst (POWLAMB,QBSAT,SATAREA,QSURF)=',worst

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(soilParPartials) :: par
    integer :: j,col,slot,m
    real(wp) :: x(size(list)),dCap(size(list),nSoilCap),p(size(list)),q(size(list))
    real(wp) :: actual(4,0:size(list)),target(4),err(4)
    complex(wp) :: z(10),y(4)

    x=.5_wp
    do j=1,size(fields)
      where(list%parname==fields(j)) x=sets(j,k)
    enddo
    where(list%parname=='MAXWATR_1') x=210._wp
    ! Unused fields may be present and nonzero, or absent from the list.
    work%par%param_adjust%FRCHZNE=.4_wp
    work%par%param_adjust%FPRIMQB=.3_wp
    work%par%param_adjust%LOGLAMB=0._wp
    call put_parset(x,list,work%par,ierr,message)
    if(ierr/=0) error stop 'put_parset'
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
    ! Derivatives must use the prepared cell rather than global scratch values.
    MPARAM%MAXWATR_2=1._wp
    MPARAM%BASERTE=0._wp
    call soilReferenceDeriv(work%par,list,idx,dCap,p,q,ierr,message)
    if(ierr/=0) error stop 'reference derivatives'
    actual(1,:)=[work%par%param_derive%POWLAMB,p]
    actual(2,:)=[work%par%param_derive%QBSAT,q]
    m=2
    allocate(work%adj%df_dPar(size(list)),work%adj%df_dS(nState))
    if(area)then
      m=4
      work%step%state1%WATR_2=sets(10,k)
      work%step%flux%EFF_PPT=rain
      call qsatexcess_diff(work,parIndex=idx)
      actual(3,:)=[work%step%flux%SATAREA,work%adj%df_dPar%SATAREA]
      actual(4,:)=[work%step%flux%QSURF,work%adj%df_dPar%QSURF]
    endif
    if(k==1)then
      call prepareSoilPartials(work,list,par,ierr,message)
      if(status==soilActive)then
        if(ierr/=0) error stop 'active setup'
        if(any(par%dPowLamb_dPar/=p).or.any(par%dQbsat_dPar/=q)) error stop 'cached derivatives'
      else if(ierr==0)then
        error stop 'premature flux activation'
      endif
    endif
    deallocate(work%adj%df_dPar,work%adj%df_dS)

    do col=0,size(list)
      z=cmplx(sets(:,k),0._wp,wp)
      if(col>0)then
        slot=findloc(fields,list(col)%parname,dim=1)
        if(slot>0) z(slot)=z(slot)+cmplx(0._wp,h,wp)
      endif
      y=reference(z)
      if(col==0)then
        target=real(y,wp)
      else
        target=aimag(y)/h
        partials=partials+m
      endif
      err=0
      err(:m)=abs(actual(:m,col)-target(:m))/max(1._wp,abs(target(:m)))
      if(.not.all(ieee_is_finite(err)).or.any(err>2.e-10_wp).or. &
         any(target(:m)==0._wp.and.actual(:m,col)/=0._wp).or. &
         abs(actual(2,col)-target(2))>2.e-10_wp*abs(target(2)))then
        print *, 'model, set, column',i,k,col
        print *, 'actual',actual(:m,col)
        print *, 'target',target(:m)
        error stop 'reference comparison'
      endif
      worst=max(worst,err)
    enddo
    cases=cases+1
  end subroutine check

  function reference(x) result(y)
    complex(wp), intent(in) :: x(10)
    complex(wp) :: y(4),sigma,zcrit
    y=0
    if(useTI)then
      sigma=2*(x(8)-3)/sqrt(acos(-1._wp))
      y(1)=moment(sigma,x(9))
    endif
    select case(SMODL%iARCH2)
      case(iopt_tens2pll_2)
        y(2)=x(1)*(1-x(2))*(x(5)+x(3)*(x(4)-x(5)))
      case(iopt_unlimfrc_2)
        y(2)=x(6)*x(1)
      case(iopt_fixedsiz_2)
        y(2)=x(7)
      case(iopt_unlimpow_2)
        y(2)=x(7)
        if(SMODL%iQBSAT==iopt_topmodel_q) y(2)=x(7)*x(1)*exp(-x(9)*log(y(1)))/(1000*x(9))
    end select
    if(area.and.real(x(10),wp)>0)then
      zcrit=(x(9)*log(y(1)*x(1)/x(10))-3)/sigma
      y(3)=1
      if(real(zcrit,wp)>0) y(3)=exp(-zcrit**2)
      y(4)=rain*y(3)
    endif
  end function reference
end program soil_reference_unit
