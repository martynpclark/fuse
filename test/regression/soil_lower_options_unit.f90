! Contract for the PJ2c.5b model inventory and intended PJ2c.6 partition rules.
program soil_lower_options_unit
  use smoothers, only: smoothstep5_w,smoothstep5_dwds
  use model_defn_types, only: UMODEL,lowerLayerOptions,soilPartitionPolicy
  use model_defn, only: AMODL,SMODL,CSTATE,NSTATE,C_FLUX,N_FLUX
  use model_defnames
  use multiparam, only: parMeta,lParam,numPar
  use uniquemodl_module, only: uniquemodl
  use assign_stt_module, only: assign_stt
  use assign_flx_module, only: assign_flx
  use assign_par_module, only: assign_par
  use par_derive_module, only: soilParIndex,nParSoil,soilParName
  implicit none
  type(UMODEL) :: m
  type(lowerLayerOptions) :: opt
  type(soilPartitionPolicy) :: policy
  integer(i4b) :: i,n,status,counts(-1:1),groups(5),last(12),key(12),j
  character(160) :: reason
  ! Literal rows in order of the four historical ARCH2 codes.
  integer, parameter :: layouts(*)=[layoutParallel,layoutSingle,layoutSingle,layoutSingle]
  integer, parameter :: roles(*)=[storageFinite,storageReference,storageReference,storageFinite]
  integer, parameter :: laws(*)=[drainParallel,drainLinear,drainRegularizedPower,drainPower]
  integer, parameter :: rates(*)=[rateParallel,rateLinear,rateTopography,rateSpecified]
  integer, parameter :: spill(*)=[sumComponents,weightAbsent,weightAbsent,weightQuintic]
  integer, parameter :: recharge(*)=[weightAbsent,weightQuintic,weightAbsent]
  integer, parameter :: tension(*)=[weightQuintic,weightQuintic,weightAbsent]
  integer :: a,b,rate,upper,component,transfer
  logical :: evap,topo

  parMeta%RFERR_MLT%nprior=0
  call checkFullDonor()
  call uniquemodl(n)
  if(n/=9504) error stop 'model count'
  last=0
  counts=0
  groups=0
  do i=1,n
    m=AMODL(i)
    ! The historical model ID is the index in this strict order. The
    ! lognormal routing block follows all gamma and unrouted models.
    key=[merge(2,1,m%iQ_TDH==8003),m%iQBSAT,m%iINTRC,m%iSNOWM,m%iQ_TDH, &
         m%iQINTF,m%iESOIL,m%iQPERC,m%iQSURF,m%iARCH2,m%iARCH1,m%iRFERR]
    if(any(key<[1,8701,8601,8501,8001,7001,6001,5001,4001,3001,2001,1001]).or. &
       any(key>[2,8702,8602,8502,8003,7002,6002,5003,4003,3004,2003,1002])) error stop 'decision code'
    if(m%iQBSAT==8702.and.m%iARCH2/=3003) error stop 'invalid direct option'
    if(m%iARCH1==2002.and.m%iARCH2==3001) error stop 'third evaporating store'
    if(m%iQPERC==5002.and.m%iARCH1/=2003) error stop 'invalid total percolation'
    do j=1,size(key)
      if(key(j)/=last(j)) exit
    enddo
    if(j>size(key)) error stop 'duplicate model'
    if(key(j)<last(j)) error stop 'model ID order'
    last=key
    if(m%iRFERR/=1002.or.m%iINTRC/=8601.or.m%iSNOWM/=8501.or.m%iQ_TDH/=8002) cycle

    ! Resolve before assigning SMODL so a previous model cannot supply decisions.
    call resolveLowerLayer(m,opt,status,reason,policy)
    counts(status)=counts(status)+1
    SMODL=m
    call inventory()
    if(m%iQPERC==5003.and.any(m%iARCH2==[3002,3003]))then
      call rejected('perc_lower requires finite groundwater storage')
      cycle
    endif
    if(status==soilRejected) error stop 'unexpected rejection'
    if(m%iARCH1/=2003.or.m%iARCH2/=3003)then
      call pending('differentiable physics requires onestate_1 and unlimpow_2')
    else if(m%iQPERC/=5002)then
      call pending('differentiable physics requires perc_w2sat')
    else if(m%iESOIL/=6001.or.m%iQINTF/=7001)then
      call pending('differentiable physics requires sequential and intflwnone')
    else if(status/=soilActive.or.reason/='')then
      error stop 'activation'
    endif

    a=m%iARCH1-2000
    b=m%iARCH2-3000
    rate=rates(b)
    if(m%iQBSAT==8702) rate=rateSpecified
    evap=any(b==[1,4]).and.a/=2
    topo=m%iQSURF==4003.or.(b==3.and.m%iQBSAT==8701)
    if(opt%stateLayout/=layouts(b).or.opt%storageRole/=roles(b).or.opt%drainageLaw/=laws(b).or. &
       opt%referenceRate/=rate.or.(opt%allowEvaporation.neqv.evap).or.(opt%requiresTopoIndex.neqv.topo)) &
      error stop 'lower layer properties'
    j=merge(5,b,m%iQBSAT==8702)
    groups(j)=groups(j)+1
    upper=weightQuintic
    if(a==3.and.m%iQSURF==4001) upper=weightAbsent
    component=merge(weightQuintic,weightAbsent,b==1)
    transfer=merge(weightQuintic,weightAbsent,b==1)
    if(any([policy%rchr2excs,policy%tens2free_1,policy%tens2free_2]/= &
           [recharge(a),tension(a),transfer])) error stop 'internal transfers'
    if(any([policy%oflow_1,policy%oflow_2,policy%oflow_2a,policy%oflow_2b]/= &
           [upper,spill(b),component,component])) error stop 'external overflow'
  enddo
  if(any(counts/=[108,282,6]).or.any(groups/=[60,48,48,84,48])) error stop 'configuration coverage'

  ! Invalid combinations not present in AMODL, including the historical
  ! exponential option. Check the output is cleared after a valid call.
  m%iQBSAT=8701
  m%iQPERC=5001
  m%iARCH1=2001
  m%iARCH2=3001
  call resolveLowerLayer(m,opt,status,partition=policy)
  if(status/=soilPending.or.policy%oflow_2/=sumComponents) error stop 'valid reset case'
  m%iARCH1=2002
  call rejected('evaporation supports at most two tension stores')
  m%iARCH1=2003
  m%iQBSAT=8702
  call rejected('direct_qbs requires unlimpow_2')
  m%iQBSAT=8701
  m%iARCH2=3005
  call rejected('unknown soil decision')
  m%iARCH2=-1
  call rejected('unknown soil decision')
  print '(a,i0,a,3(i0,1x),a,5(i0,1x))','soil_lower_options_unit PASS models=',n, &
    ', rejected/pending/active=',counts,' parallel/linear/derived/fixed/direct=',groups

contains
  ! Check the selected weighting function independently of the flux wiring
  ! planned for PJ2c.6. Non-binary capacities exercise endpoint rounding.
  subroutine checkFullDonor()
    real(wp), parameter :: capacities(*)=[1.1_wp,73.3_wp,128._wp,517.7_wp]
    real(wp), parameter :: inflow=13.5_wp
    real(wp) :: c,width,w,dw,transfer
    integer :: k
    do k=1,size(capacities)
      c=capacities(k)
      width=.05_wp*c
      w=smoothstep5_w(c,c,width)
      dw=smoothstep5_dwds(c,c,width)
      transfer=inflow*w
      if(transfer/=inflow.or.dw/=0._wp) error stop 'full donor must transmit all inflow with zero weight slope'
      if(smoothstep5_w(c+width,c,width)/=1._wp) error stop 'overfull donor'
      if(smoothstep5_w(c-width,c,width)/=0._wp) error stop 'transfer onset'
      if(abs(smoothstep5_w(c-width/2,c,width)-.5_wp)>1.e-13_wp) error stop 'transfer midpoint'
    enddo
  end subroutine checkFullDonor

  subroutine pending(expected)
    character(*), intent(in) :: expected
    if(status/=soilPending.or.reason/=expected) error stop 'pending status or reason'
  end subroutine pending

  subroutine rejected(expected)
    character(*), intent(in) :: expected
    call resolveLowerLayer(m,opt,status,reason,policy)
    if(status/=soilRejected.or.reason/=expected) error stop 'rejection status or reason'
    if(any([opt%stateLayout,opt%storageRole,opt%drainageLaw,opt%referenceRate]/=0).or. &
       opt%allowEvaporation.or.opt%requiresTopoIndex) error stop 'stale properties'
    if(any([policy%rchr2excs,policy%tens2free_1,policy%tens2free_2,policy%oflow_1, &
            policy%oflow_2,policy%oflow_2a,policy%oflow_2b]/=weightAbsent)) error stop 'stale policy'
  end subroutine rejected

  subroutine inventory()
    character(512) :: flux,pars,actual
    character(160) :: message
    integer(i4b) :: idx(nParSoil),ierr,k,l,pos
    integer, allocatable :: ids(:)
    call assign_stt()
    call assign_flx()
    call assign_par('differentiable')
    ! Compact PJ2c.5b fixtures in external list order, independent of the resolver.
    pars='RFERR_MLT'
    select case(m%iARCH1)
    case(2001)
      ids=[9003,9004]
      flux='EFF_PPT EVAP_1 TENS2FREE_1'
    case(2002)
      ids=[9001,9002,9004]
      flux='EFF_PPT EVAP_1A EVAP_1B RCHR2EXCS TENS2FREE_1'
      pars=trim(pars)//' FRCHZNE'
    case(2003)
      ids=[9005]
      flux='EFF_PPT EVAP_1'
    end select
    flux=trim(flux)//' QPERC_12 QINTF_1 OFLOW_1 QSURF EVAP_2'
    pars=trim(pars)//' FRACTEN MAXWATR_1'
    if(m%iARCH2==3001)then
      ids=[ids,9006,9007,9008]
      flux=trim(flux)//' TENS2FREE_2 QBASE_2A QBASE_2B QBASE_2 OFLOW_2A OFLOW_2B OFLOW_2'
    else
      ids=[ids,9009]
      flux=trim(flux)//' QBASE_2 OFLOW_2'
    endif
    if(NSTATE/=size(ids)) error stop 'state count'
    if(any(CSTATE%iSNAME/=ids)) error stop 'state inventory'
    actual=''
    do k=1,N_FLUX
      actual=trim(actual)//' '//trim(C_FLUX(k)%FNAME)
    enddo
    if(adjustl(actual)/=flux) error stop 'flux inventory'

    select case(m%iARCH2)
    case(3001); pars=trim(pars)//' PERCFRAC FPRIMQB MAXWATR_2 QBRATE_2A QBRATE_2B'
    case(3002); pars=trim(pars)//' MAXWATR_2 QB_PRMS'
    case(3003)
      pars=trim(pars)//' MAXWATR_2 BASERTE'
      if(m%iQBSAT==8701.or.m%iQSURF==4003) pars=trim(pars)//' LOGLAMB'
      pars=trim(pars)//' QB_POWR'
    case(3004); pars=trim(pars)//' MAXWATR_2 BASERTE QB_POWR'
    end select
    if(m%iESOIL==6002) pars=trim(pars)//' RTFRAC1'
    if(m%iQPERC==5003)then
      pars=trim(pars)//' SACPMLT SACPEXP'
    else
      pars=trim(pars)//' PERCRTE PERCEXP'
    endif
    if(m%iQINTF==7002) pars=trim(pars)//' IFLWRTE'
    select case(m%iQSURF)
    case(4001); pars=trim(pars)//' AXV_BEXP'
    case(4002); pars=trim(pars)//' SAREAMAX'
    case(4003)
      if(m%iARCH2/=3003) pars=trim(pars)//' LOGLAMB'
      if(m%iARCH2<=3002) pars=trim(pars)//' QB_POWR'
    end select
    actual=''
    do k=1,numPar
      actual=trim(actual)//' '//trim(lParam(k)%parname)
    enddo
    if(adjustl(actual)/=pars)then
      print *,i,trim(actual)
      print *,trim(pars)
      error stop 'parameter inventory'
    endif
    if(status==soilRejected) return
    call soilParIndex(lParam(:numPar),idx,ierr,message)
    if(ierr/=0) error stop 'parameter mapping'
    do k=1,nParSoil
      pos=0
      do l=1,numPar
        if(lParam(l)%parname==soilParName(k)) pos=l
      enddo
      if(idx(k)/=pos) error stop 'active parameter column'
    enddo
  end subroutine inventory
end program soil_lower_options_unit
