! Run without arguments for CTest, or provide an output CSV path.
program soil_option_matrix_unit
  use model_defn, only: AMODL, SMODL, CSTATE, NSTATE
  use model_defnames
  use uniquemodl_module, only: uniquemodl
  use assign_stt_module, only: assign_stt
  implicit none
  integer(i4b) :: i,j,n,rows,status,expected,counts(-1:1),key(7),out
  integer(i4b), allocatable :: seen(:,:),upper(:),lower(:),ids(:)
  character(8), parameter :: labels(-1:1)=[character(8) :: 'rejected','pending','active']
  character(160) :: reason
  character(:), allocatable :: path,states
  logical :: export

  export=command_argument_count()==1
  if(command_argument_count()>1) error stop 'usage: soil_option_matrix_unit [output.csv]'
  if(export)then
    call get_command_argument(1,length=n)
    allocate(character(n) :: path)
    call get_command_argument(1,path)
    open(newunit=out,file=path,status='replace',action='write')
    write(out,'(a)') 'example_model_id,ARCH1,ARCH2,QSURF,QPERC,ESOIL,QINTF,QBSAT,nState,state_ids,status,reason'
  endif

  call uniquemodl(n)
  if(n/=9504) error stop 'unexpected full enumeration'
  allocate(seen(size(key),n))
  rows=0
  counts=0
  do i=1,n
    SMODL=AMODL(i)
    associate(s=>SMODL)
      ! Choose exactly one representative of each seven-decision soil model.
      if(s%iRFERR/=iopt_multiplc_e.or.s%iINTRC/=iopt_no_intrcep.or. &
         s%iSNOWM/=iopt_no_snowmod.or.s%iQ_TDH/=iopt_no_routing) cycle
      key=[s%iARCH1,s%iARCH2,s%iQSURF,s%iQPERC,s%iESOIL,s%iQINTF,s%iQBSAT]
      do j=1,rows
        if(all(key==seen(:,j))) error stop 'duplicate soil model'
      enddo
      rows=rows+1
      seen(:,rows)=key
      if(any(desc_str2int(desc_int2str(key))/=key)) error stop 'decision name round trip'

      ! Independent checks of enumeration, compatibility and the PJ2b baseline.
      if(s%iARCH1==iopt_tension2_1.and.s%iARCH2==iopt_tens2pll_2) error stop 'three tension stores'
      if(s%iARCH1/=iopt_onestate_1.and.s%iQPERC==iopt_perc_w2sat) error stop 'split perc_w2sat'
      if(s%iQBSAT==iopt_direct_qbs.and.s%iARCH2/=iopt_unlimpow_2) error stop 'direct_qbs architecture'
      expected=soilPending
      if(s%iQPERC==iopt_perc_lower.and.any(s%iARCH2==[iopt_unlimpow_2,iopt_unlimfrc_2])) expected=soilRejected
      if(s%iARCH1==iopt_onestate_1.and.s%iARCH2==iopt_unlimpow_2.and.s%iQPERC==iopt_perc_w2sat.and. &
         s%iESOIL==iopt_sequential.and.s%iQINTF==iopt_intflwnone) expected=soilActive
      call classifySoil(s,status,reason)
      if(status/=expected.or.((status==soilActive).neqv.(len_trim(reason)==0)))then
        print *, 'model, expected, actual, reason',i,expected,status,trim(reason)
        error stop 'soil eligibility'
      endif
      counts(status)=counts(status)+1

      call assign_stt()
      select case(s%iARCH1)
        case(iopt_onestate_1)
          upper=[iopt_WATR_1]
        case(iopt_tension1_1)
          upper=[iopt_TENS_1,iopt_FREE_1]
        case(iopt_tension2_1)
          upper=[iopt_TENS1A,iopt_TENS1B,iopt_FREE_1]
        case default
          error stop 'unknown upper architecture'
      end select
      if(s%iARCH2==iopt_tens2pll_2)then
        lower=[iopt_TENS_2,iopt_FREE2A,iopt_FREE2B]
      else
        lower=[iopt_WATR_2]
      endif
      ids=[upper,lower]
      if(nState/=size(ids).or.size(cState)/=nState) error stop 'state count'
      if(any(cState%iSNAME/=ids)) error stop 'state ordering'
      if(any(desc_str2int(desc_int2str(ids))/=ids)) error stop 'state name round trip'
      if(export)then
        states=trim(desc_int2str(ids(1)))
        do j=2,nState
          states=states//' '//trim(desc_int2str(ids(j)))
        enddo
        write(out,'(i0,7(",",a),",",i0,3(",",a))') i,desc_int2str(key),nState,states,trim(labels(status)),trim(reason)
      endif
    end associate
  enddo
  if(export) close(out)
  if(rows/=396.or.any(counts/=[108,282,6])) error stop 'soil option totals'

  ! This hypothetical layout can be described but must never be activated.
  SMODL%iARCH1=iopt_tension2_1
  SMODL%iARCH2=iopt_tens2pll_2
  SMODL%iQBSAT=iopt_topmodel_q
  SMODL%iQPERC=iopt_perc_f2sat
  call classifySoil(SMODL,status,reason)
  if(status/=soilRejected.or.index(reason,'two tension stores')==0) error stop 'evaporation restriction'
  call assign_stt()
  if(any(cState%iSNAME/=[iopt_TENS1A,iopt_TENS1B,iopt_FREE_1,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B])) &
    error stop 'layout independent of eligibility'
  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  call assign_stt()
  if(size(cState)/=nState.or.any(cState%iSNAME/=[iopt_WATR_1,iopt_WATR_2])) error stop 'state resize'
  print '(a,i0,3(a,i0))','soil_option_matrix_unit PASS total=',rows,', active=',counts(soilActive), &
    ', pending=',counts(soilPending),', rejected=',counts(soilRejected)
end program soil_option_matrix_unit
