! Independent complex-step check of interflow from physical parameters
! and primitive stores. Include inactive columns and both state orderings.
program soil_interflow_unit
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
  use par_derive_module, only: par_derive,soilCapacityDeriv,nParSoil,soilParName,nSoilCap
  use xtry_2_str_module, only: XTRY_2_STR
  use qinterflow_diff_module, only: qinterflow_diff
  implicit none
  real(wp), parameter :: h=1.e-25_wp
  real(wp), parameter :: rates(*)=[0._wp,3.625_wp],fractions(*)=[.25_wp,.5_wp,.75_wp]
  integer, parameter :: nPoints=7
  type(par_id) :: extra(nParSoil+3)
  integer(i4b) :: n,i,status,models,cases,entries,rejected,counts(2)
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
    select case(SMODL%iQINTF)
    case(iopt_intflwnone); counts(1)=counts(1)+1
    case(iopt_intflwsome); counts(2)=counts(2)+1
    end select
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(extra)
  enddo
  if(models/=288.or.rejected/=108.or.cases/=models*2*nPoints*size(rates)*size(fractions)) error stop 'interflow coverage'
  if(any(counts/=144)) error stop "interflow option coverage"
  print '(a,i0,a,i0,a,i0,a,3es12.4)','soil_interflow_unit PASS models=',models,', cases=',cases, &
    ', partials=',entries,', max scaled errors (value,state,parameter)=',worst

contains
  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(fuse_work) :: w
    integer(i4b) :: idx(nParSoil),ierr,r,k,t,j,col
    character(256) :: message
    real(wp) :: p(size(list)),x(NSTATE),y,ds(NSTATE),dp(size(list)),dc(size(list),nSoilCap)
    real(wp) :: fill(nPoints),u,v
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
    do r=1,size(fractions)
      where(list%parname=='FRACTEN') p=fractions(r)
      ! Exact binary ties, plus trials immediately below and above capacity.
      fill=[0._wp, .125_wp, fractions(r)-2._wp**(-28), fractions(r), &
            fractions(r)+2._wp**(-28), .875_wp, 1._wp]
      do t=1,size(rates)
        where(list%parname=='IFLWRTE') p=rates(t)
        call put_parset(p,list,w%par,ierr,message)
        if(ierr/=0) error stop 'interflow insertion'
        call par_derive(w%par,'differentiable',ierr,message)
        if(ierr/=0) error stop 'interflow setup'
        call soilCapacityDeriv(w%par,list,idx,dc,ierr,message)
        if(ierr/=0) error stop 'interflow derivatives'
        do k=1,nPoints
          u=fill(k)
          v=1._wp-u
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
              case default; error stop 'unexpected interflow state'
              end select
            enddo
            call XTRY_2_STR(x,w%step%state1,c)
          end associate
          associate(s=>w%adj%df_dS,a=>w%adj%df_dPar,q=>w%step%flux)
            s%QINTF_1=42
            a%QINTF_1=42
            s%QBASE_2=17
            a%QBASE_2=17
            call qinterflow_diff(w)
            y=q%QINTF_1
            if(any(s%QINTF_1/=42).or.any(a%QINTF_1/=42)) error stop 'forward request'
            call qinterflow_diff(w,.true.)
            if(any(a%QINTF_1/=42).or.q%QINTF_1/=y) error stop 'state request'
            ds=s%QINTF_1
            s%QINTF_1=42
            call qinterflow_diff(w,.false.,idx,dc)
            if(any(s%QINTF_1/=42).or.q%QINTF_1/=y) error stop 'parameter request'
            dp=a%QINTF_1
            a%QINTF_1=42
            call qinterflow_diff(w,.true.,idx,dc)
            if(q%QINTF_1/=y.or.any(s%QINTF_1/=ds).or.any(a%QINTF_1/=dp)) error stop 'joint request'
            if(any(s%QBASE_2/=17).or.any(a%QBASE_2/=17)) error stop 'unrelated flux changed'
          end associate
          if(SMODL%iQINTF==iopt_intflwnone)then
            if(y/=0.or.any(ds/=0).or.any(dp/=0)) error stop 'disabled interflow'
          endif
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
    complex(wp) :: capacity,fraction,rate,free,q
    integer :: j
    q=0
    if(SMODL%iQINTF==iopt_intflwnone) return
    do j=1,size(list)
      select case(list(j)%parname)
      case('MAXWATR_1'); capacity=z(NSTATE+j)
      case('FRACTEN'); fraction=z(NSTATE+j)
      case('IFLWRTE'); rate=z(NSTATE+j)
      end select
    enddo
    free=0
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_WATR_1)
        ! Continue the dry branch at the kink. Differentiate the wet
        ! expression only when total water exceeds tension capacity.
        if(real(z(j),wp)>real(capacity*fraction,wp)) free=z(j)-capacity*fraction
      case(iopt_FREE_1)
        free=z(j)
      end select
    enddo
    q=rate*free/(capacity-capacity*fraction)
  end function reference

  subroutine compare(actual,target,group,col)
    real(wp), intent(in) :: actual,target
    integer, intent(in) :: group,col
    real(wp) :: err
    err=abs(actual-target)/max(1._wp,abs(target))
    if(.not.ieee_is_finite(actual).or..not.ieee_is_finite(target).or.err>2.e-11_wp)then
      print *,'model, case, group, column',i,cases+1,group,col
      print *,'actual, target',actual,target
      error stop 'interflow comparison'
    endif
    worst(group)=max(worst(group),err)
  end subroutine compare
end program soil_interflow_unit
