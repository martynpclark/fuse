! Verify capacity partials against perturbations of the actual BUCKETSIZE routine.
! Fraction endpoints are algebraic limits, not permission to divide by a zero capacity.
program soil_capacity_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL,AMODL
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar,DPARAM,MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work,fuse_param
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use assign_stt_module, only: assign_stt
  use par_insert_module, only: put_parset
  use par_derive_module
  use soil_partials_module, only: prepareSoilPartials,soilParPartials
  implicit none
  real(wp), parameter :: sets(5,6)=reshape([ &
    193.7_wp,673.3_wp,.42_wp,.37_wp,.61_wp, &
    731._wp,69._wp,.81_wp,.82_wp,.17_wp, &
    200._wp,400._wp,0._wp,.4_wp,.8_wp, &
    200._wp,400._wp,1._wp,.7_wp,.2_wp, &
    73._wp,641._wp,.3_wp,0._wp,1._wp, &
    73._wp,641._wp,.6_wp,1._wp,0._wp],[5,6])
  type(par_id) :: extra(nParSoil+3)
  integer(i4b) :: i,k,n,status,idx(nParSoil),ierr,models,rejected,checks,cases
  real(wp) :: worst,balance,invalid(size(extra),nSoilCap)
  character(256) :: message
  type(fuse_param) :: base
  logical :: upperSplit,lowerSplit

  parMeta%RFERR_MLT%nprior=0
  extra%parname=[character(9) :: 'MBASE',soilParName(nParSoil:1:-1),'TIMEDELAY','RFERR_MLT']
  models=0
  rejected=0
  cases=0
  checks=0
  worst=0._wp
  balance=0._wp
  call uniquemodl(n)
  do i=1,n
    SMODL=AMODL(i)
    if(SMODL%iRFERR/=iopt_multiplc_e.or.SMODL%iINTRC/=iopt_no_intrcep.or. &
       SMODL%iSNOWM/=iopt_no_snowmod.or.SMODL%iQ_TDH/=iopt_no_routing) cycle
    call classifySoil(SMODL,status)
    if(status==soilRejected)then
      call soilCapacityDeriv(base,extra,idx,invalid,ierr,message)
      if(ierr==0.or.any(idx/=0).or.any(invalid/=0._wp)) error stop 'invalid model'
      rejected=rejected+1
      cycle
    endif
    models=models+1
    call assign_par('differentiable')
    call assign_stt()
    upperSplit=SMODL%iARCH1==iopt_tension2_1
    lowerSplit=SMODL%iARCH2==iopt_tens2pll_2
    do k=1,size(sets,2)
      call check(lParam(:numPar))
      call check(extra)
    enddo
  enddo
  if(models/=288.or.rejected/=108.or.cases/=3456) error stop 'coverage'
  call soilCapacityDeriv(base,extra,idx,invalid(:,:7),ierr,message)
  if(ierr==0.or.any(idx/=0).or.any(invalid(:,:7)/=0._wp)) error stop 'capacity dimension'
  call soilCapacityDeriv(base,extra,idx,invalid(2:,:),ierr,message)
  if(ierr==0.or.any(idx/=0).or.any(invalid(2:,:)/=0._wp)) error stop 'parameter dimension'
  print '(a,i0,a,i0,a,i0,a,2es12.4)','soil_capacity_unit PASS models=',models,', cases=',cases, &
    ', entries=',checks,', max scaled error and closure=',worst,balance

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    real(wp) :: x(size(list)),trial(size(list)),d(size(list),nSoilCap),lo(nSoilCap),hi(nSoilCap)
    real(wp) :: fd(nSoilCap),err(nSoilCap),a,b,h,residual(4)
    type(fuse_work) :: work
    type(soilParPartials) :: par
    integer :: j
    ! Supply nonzero defaults for unused splits to catch accidental dependence.
    base%param_adjust%FRCHZNE=.57_wp
    base%param_adjust%FPRIMQB=.43_wp
    x=.5_wp
    where(list%parname=='MAXWATR_1') x=sets(1,k)
    where(list%parname=='MAXWATR_2') x=sets(2,k)
    where(list%parname=='FRACTEN') x=sets(3,k)
    where(list%parname=='FRCHZNE') x=sets(4,k)
    where(list%parname=='FPRIMQB') x=sets(5,k)
    where(list%parname=='LOGLAMB') x=5._wp
    where(list%parname=='QB_POWR') x=2._wp
    call put_parset(x,list,base,ierr,message)
    if(ierr/=0) error stop 'parameter insertion'
    ! Distinguish cell-local inputs from the last global forward evaluation.
    MPARAM%MAXWATR_1=1._wp
    MPARAM%MAXWATR_2=2._wp
    MPARAM%FRACTEN=.9_wp
    call soilCapacityDeriv(base,list,idx,d,ierr,message)
    if(ierr/=0.or..not.all(ieee_is_finite(d))) error stop 'capacity setup'
    if(.not.upperSplit.and.any(d(:,5:6)/=0._wp)) error stop 'unused tension split'
    if(.not.lowerSplit.and.any(d(:,7:8)/=0._wp)) error stop 'unused free split'
    do j=1,size(list)
      ! Each equation is affine in each parameter separately. A wide secant
      ! reduces roundoff and becomes one-sided at either fraction endpoint.
      h=.0625_wp
      if(any(list(j)%parname==['MAXWATR_1','MAXWATR_2'])) h=8._wp
      a=x(j)-h
      b=x(j)+h
      if(any(list(j)%parname==['FRACTEN','FRCHZNE','FPRIMQB']))then
        a=max(0._wp,a)
        b=min(1._wp,b)
      endif
      trial=x
      trial(j)=a
      call forward(trial,list,lo)
      trial(j)=b
      call forward(trial,list,hi)
      fd=(hi-lo)/(b-a)
      err=abs(d(j,:)-fd)/max(1._wp,abs(fd))
      if(.not.all(ieee_is_finite(err)).or.any(err>1.e-11_wp).or.any(fd==0._wp.and.d(j,:)/=0._wp))then
        print *, 'model, set, parameter, errors',i,k,list(j)%parname,err
        error stop 'capacity derivative'
      endif
      worst=max(worst,maxval(err))
      checks=checks+nSoilCap

      residual=0._wp
      residual(1)=d(j,1)+d(j,3)-merge(1._wp,0._wp,list(j)%parname=='MAXWATR_1')
      residual(2)=d(j,2)+d(j,4)-merge(1._wp,0._wp,list(j)%parname=='MAXWATR_2')
      if(upperSplit) residual(3)=d(j,5)+d(j,6)-d(j,1)
      if(lowerSplit) residual(4)=d(j,7)+d(j,8)-d(j,4)
      balance=max(balance,maxval(abs(residual))/max(1._wp,maxval(abs(d(j,:)))))
      if(balance>1.e-13_wp) error stop 'capacity partition derivative'
    enddo

    if(status==soilActive.and.k==1)then
      call put_parset(x,list,work%par,ierr,message)
      if(ierr/=0) error stop 'active insertion'
      work%par%param_adjust%FRCHZNE=.4_wp
      work%par%param_adjust%FPRIMQB=.3_wp
      MPARAM=work%par%param_adjust
      call par_derive(work%par,'differentiable',ierr,message)
      if(ierr/=0) error stop 'active derivation'
      allocate(work%adj%df_dPar(size(list)))
      call prepareSoilPartials(work,list,par,ierr,message)
      if(ierr/=0) error stop 'active preparation'
      if(any(par%dCap_dPar/=d).or.any(par%parIndex/=idx)) error stop 'cached derivatives'
    endif
    cases=cases+1
  end subroutine check

  subroutine forward(x,list,y)
    real(wp), intent(in) :: x(:)
    type(par_id), intent(in) :: list(:)
    real(wp), intent(out) :: y(nSoilCap)
    type(fuse_param) :: trial
    trial=base
    call put_parset(x,list,trial,ierr,message)
    if(ierr/=0) error stop 'forward insertion'
    call bucketsize()
    associate(q=>DPARAM)
      y=[q%MAXTENS_1,q%MAXTENS_2,q%MAXFREE_1,q%MAXFREE_2,q%MAXTENS_1A,q%MAXTENS_1B,q%MAXFREE_2A,q%MAXFREE_2B]
    end associate
    ! Project the legacy routine's scratch fields onto the selected structure.
    if(.not.upperSplit) y(5:6)=0._wp
    if(.not.lowerSplit) y(7:8)=0._wp
  end subroutine forward
end program soil_capacity_unit
