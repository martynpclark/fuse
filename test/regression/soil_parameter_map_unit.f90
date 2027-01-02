! Exercise the production parameter lists independently of flux activation.
! Optional argument: CSV path for the compatible soil parameter inventory.
program soil_parameter_map_unit
  use model_defn, only: AMODL, SMODL
  use model_defnames
  use multiparam, only: parMeta, lParam, numPar, MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_param
  use uniquemodl_module, only: uniquemodl
  use assign_par_module, only: assign_par
  use par_derive_module
  implicit none
  integer(i4b) :: i,n,j,status,idx(nParSoil),ierr,counts(-1:1),hits(nParSoil),out
  integer(i4b) :: key(7), tests
  character(:), allocatable :: path
  character(256) :: message
  logical :: export
  type(par_id) :: extra(nParSoil+5)

  export=command_argument_count()==1
  if(command_argument_count()>1) error stop 'usage: soil_parameter_map_unit [output.csv]'
  if(export)then
    call get_command_argument(1,length=n)
    allocate(character(n) :: path)
    call get_command_argument(1,path)
    open(newunit=out,file=path,status='replace',action='write')
    write(out,'(a,*(:,",",a))') 'example_model_id,ARCH1,ARCH2,QSURF,QPERC,ESOIL,QINTF,QBSAT,nSoil', &
      (trim(soilParName(j)),j=1,nParSoil)
  endif
  ! The original ten slots are part of the PJ2b interface.
  if(any(soilParName/=[character(9) :: 'MAXWATR_1','MAXWATR_2','FRACTEN','AXV_BEXP','PERCRTE', &
    'PERCEXP','BASERTE','QB_POWR','SAREAMAX','LOGLAMB','FRCHZNE','PERCFRAC','FPRIMQB','QBRATE_2A', &
    'QBRATE_2B','QB_PRMS','RTFRAC1','SACPMLT','SACPEXP','IFLWRTE'])) error stop 'soil parameter slots'
  extra%parname=[character(9) :: 'TIMEDELAY','TISHAPE',soilParName(nParSoil:1:-1),'FRACLOWZ','MBASE','RFERR_MLT']
  parMeta%RFERR_MLT%nprior=0
  counts=0
  hits=0
  tests=0
  call uniquemodl(n)
  do i=1,n
    SMODL=AMODL(i)
    associate(s=>SMODL)
      if(s%iRFERR/=iopt_multiplc_e.or.s%iINTRC/=iopt_no_intrcep.or. &
         s%iSNOWM/=iopt_no_snowmod.or.s%iQ_TDH/=iopt_no_routing) cycle
      key=[s%iARCH1,s%iARCH2,s%iQSURF,s%iQPERC,s%iESOIL,s%iQINTF,s%iQBSAT]
    end associate
    call classifySoil(SMODL,status)
    counts(status)=counts(status)+1
    if(status==soilRejected)then
      call soilParIndex(extra,idx,ierr,message)
      if(ierr==0.or.any(idx/=0)) call fail('invalid structure accepted')
      cycle
    endif
    call checkModel()
  enddo
  if(export) close(out)
  if(any(counts/=[108,282,6]).or.any(hits==0)) error stop 'incomplete map coverage'
  print '(a,i0,3(a,i0))','soil_parameter_map_unit PASS compatible=',sum(counts(0:1)), &
    ', rejected=',counts(-1),', slots=',count(hits>0),', missing/duplicate checks=',tests

contains
  subroutine checkModel()
    integer(i4b) :: k,expected(nParSoil),column,filtered
    logical :: topo
    type(par_id), allocatable :: list(:),trial(:)
    type(fuse_param) :: par
    real(wp), allocatable :: dtens(:),dq0(:)

    topo=SMODL%iQSURF==iopt_tmdl_param.or. &
         (SMODL%iARCH2==iopt_unlimpow_2.and.SMODL%iQBSAT==iopt_topmodel_q)
    call assign_par('original')
    if(count(lParam(:numPar)%parname=='TISHAPE')/=merge(1,0,topo)) call fail('original gamma shape')
    if(count(lParam(:numPar)%parname=='FRACLOWZ')/=merge(1,0,SMODL%iARCH1==iopt_tension2_1)) &
      call fail('original FRACLOWZ')
    ! Independently derive the expected order from the original production list.
    list=pack(lParam(:numPar),lParam(:numPar)%parname/='FRACLOWZ'.and.lParam(:numPar)%parname/='TISHAPE')
    call assign_par('differentiable')
    if(numPar/=size(list)) call fail('parameter count')
    if(any(lParam(:numPar)%parname/=list%parname)) call fail('parameter order')
    call soilParIndex(lParam(:numPar),idx,ierr,message)
    if(ierr/=0) call fail(message)
    expected=0
    do k=1,numPar
      where(soilParName==list(k)%parname) expected=k
    enddo
    if(any(idx/=expected).or.count(idx>0)/=numPar-1) call fail('unexpected active columns')
    if(any(idx==1).or.list(1)%parname/='RFERR_MLT') call fail('rainfall column')
    hits=hits+merge(1,0,idx>0)
    if(export) write(out,'(i0,7(",",a),*(:,",",i0))') i,desc_int2str(key),count(idx>0),idx

    ! Reuse a single superset with every soil parameter in reverse slot order.
    call soilParIndex(extra,idx,ierr,message)
    if(ierr/=0) call fail(message)
    do k=1,nParSoil
      if(idx(k)/=merge(nParSoil+3-k,0,expected(k)>0)) call fail('superset map')
    enddo
    ! Actual lists with snow and routing columns must give the same soil names.
    SMODL%iSNOWM=iopt_temp_index
    SMODL%iQ_TDH=iopt_rout_gamma
    call assign_par('differentiable')
    call soilParIndex(lParam(:numPar),idx,ierr,message)
    if(ierr/=0.or.any(idx/=merge(expected+6,0,expected>0))) call fail('snow and routing')
    SMODL=AMODL(i)
    call assign_par('differentiable')

    ! Missing and duplicate active parameters must fail without leaking partial indices.
    do k=1,nParSoil
      column=expected(k)
      if(column==0) cycle
      do filtered=1,2
        trial=list
        if(filtered==1)then
          trial(column)%parname='MBASE'
        else
          trial(1)%parname=soilParName(k)
        endif
        call soilParIndex(trial,idx,ierr,message)
        if(ierr==0.or.any(idx/=0).or.index(message,trim(soilParName(k)))==0) call fail('invalid list accepted')
        tests=tests+1
      enddo
    enddo

    ! An absent index distribution must not require valid Weibull inputs.
    MPARAM%MAXWATR_1=200._wp
    MPARAM%MAXWATR_2=400._wp
    MPARAM%FRACTEN=.5_wp
    MPARAM%FRCHZNE=.35_wp
    MPARAM%FPRIMQB=.6_wp
    MPARAM%QBRATE_2A=.01_wp
    MPARAM%QBRATE_2B=.1_wp
    MPARAM%QB_PRMS=.05_wp
    MPARAM%RTFRAC1=.6_wp
    MPARAM%BASERTE=5._wp
    MPARAM%QB_POWR=2._wp
    MPARAM%LOGLAMB=merge(5._wp,0._wp,topo)
    par%param_adjust=MPARAM
    call par_derive(par,'differentiable',ierr,message)
    if(ierr/=0) call fail(message)
    if((par%param_derive%POWLAMB>0._wp).neqv.topo) call fail('topographic index dependency')
    allocate(dtens(numPar),dq0(numPar))
    call soilParDeriv(par,list,idx,dtens,dq0,ierr,message)
    if(status==soilPending)then
      if(ierr==0.or.any(idx/=0).or.any(dtens/=0._wp).or.any(dq0/=0._wp)) call fail('pending derivatives')
    else
      if(ierr/=0.or.any(idx/=expected)) call fail('active derivatives')
    endif
  end subroutine checkModel

  subroutine fail(reason)
    character(*), intent(in) :: reason
    print *, 'model ',i,' ',desc_int2str(key),' ',trim(reason)
    error stop 'soil parameter map'
  end subroutine fail
end program soil_parameter_map_unit
