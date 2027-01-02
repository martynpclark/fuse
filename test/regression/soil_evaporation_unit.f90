! Compare the production evaporation component with an independent complex-step
! reference. Rebuild the capacities and root fractions from physical parameters
! for every perturbation. No production smoother or derivative enters the reference.
program soil_evaporation_unit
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
  use par_derive_module, only: par_derive,soilCapacityDeriv,nParSoil,nSoilCap
  use xtry_2_str_module, only: XTRY_2_STR
  use soil_partials_module, only: soilInputPartials,iPet,iEffPpt
  use mod_derivs_diff_module, only: evaporation_diff
  use smoothers, only: evap_eps
  implicit none
  real(wp), parameter :: h=1.e-25_wp,roots(*)=[0._wp,.375_wp,1._wp]
  real(wp), parameter :: fills(*)=[0._wp,1.e-9_wp,.3125_wp,.999_wp,1._wp,1.001_wp,1.5_wp]
  integer(i4b) :: n,i,status,models,cases,entries,rejected
  real(wp) :: worst(4)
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
    call assign_par('differentiable')
    call assign_stt()
    call check(lParam(:numPar))
    CSTATE=CSTATE(NSTATE:1:-1)
    call check(lParam(numPar:1:-1))
  enddo
  if(models/=288.or.rejected/=108.or.cases/=models*2*2*size(fills)*size(roots)) error stop 'evaporation coverage'
  print '(a,i0,a,i0,a,i0,a,4es12.4)','soil_evaporation_unit PASS models=',models,', cases=',cases, &
    ', partials=',entries,', max scaled errors (value,state,parameter,input)=',worst

contains

  subroutine check(list)
    type(par_id), intent(in) :: list(:)
    type(fuse_work) :: w
    type(soilInputPartials) :: inputs
    real(wp) :: p(size(list)),x(NSTATE),dc(size(list),nSoilCap),pet,u,v
    real(wp) :: y(4),ds(4,NSTATE),dp(4,size(list)),di(4,2)
    complex(wp) :: z(NSTATE+size(list)+2),trial(size(z)),ref(4)
    integer(i4b) :: idx(nParSoil),ierr,r,k,t,j,col
    character(256) :: message
    allocate(w%adj%df_dS(NSTATE),w%adj%df_dPar(size(list)))
    w%par%param_adjust%FRCHZNE=.375_wp
    w%par%param_adjust%FPRIMQB=.25_wp
    p=.5_wp
    where(list%parname=='MAXWATR_1') p=128._wp
    where(list%parname=='MAXWATR_2') p=512._wp
    where(list%parname=='FRCHZNE') p=.375_wp
    where(list%parname=='FPRIMQB') p=.25_wp
    where(list%parname=='LOGLAMB') p=5._wp
    where(list%parname=='QB_POWR') p=2._wp
    do r=1,size(roots)
      where(list%parname=='RTFRAC1') p=roots(r)
      ! Also vary the active capacities without moving the state during differentiation.
      where(list%parname=='FRACTEN') p=.25_wp*r
      call put_parset(p,list,w%par,ierr,message)
      if(ierr/=0) error stop 'evaporation insertion'
      call par_derive(w%par,'differentiable',ierr,message)
      if(ierr/=0) error stop 'evaporation setup'
      call soilCapacityDeriv(w%par,list,idx,dc,ierr,message)
      if(ierr/=0) error stop 'evaporation capacities'
      do k=1,size(fills)
        u=fills(k)
        v=fills(1+mod(k+1,size(fills)))
        associate(c=>w%par%param_derive)
          do j=1,NSTATE
            select case(CSTATE(j)%iSNAME)
            case(iopt_WATR_1); x(j)=u*c%MAXTENS_1
            case(iopt_TENS_1); x(j)=min(u,1._wp)*c%MAXTENS_1
            case(iopt_TENS1A); x(j)=min(u,1._wp)*c%MAXTENS_1A
            case(iopt_TENS1B); x(j)=min(v,1._wp)*c%MAXTENS_1B
            case(iopt_WATR_2); x(j)=v*c%MAXTENS_2
            case(iopt_TENS_2); x(j)=min(v,1._wp)*c%MAXTENS_2
            case(iopt_FREE_1); x(j)=.2_wp*c%MAXFREE_1
            case(iopt_FREE2A); x(j)=.5_wp*c%MAXFREE_2A
            case(iopt_FREE2B); x(j)=.6_wp*c%MAXFREE_2B
            case default; error stop 'unexpected evaporation state'
            end select
          enddo
          call XTRY_2_STR(x,w%step%state1,c)
        end associate
        do t=0,1
          pet=5.25_wp*t
          w%step%force%PET=pet
          call evaporation_diff(w,.false.)
          y=row(w%step%flux)
          if(any(y<0._wp).or.y(3)+y(4)>pet+1.e-12_wp) error stop 'evaporation budget'
          associate(s=>w%adj%df_dS,a=>w%adj%df_dPar)
            call poison(s)
            call poison(a)
            call evaporation_diff(w,.true.)
            if(any(rows(a)/=42._wp)) error stop 'unexpected parameter write'
            ds=rows(s)
            call poison(s)
            call evaporation_diff(w,.false.,idx,dc)
            if(any(rows(s)/=42._wp)) error stop 'unexpected state write'
            dp=rows(a)
            call poison(a)
            call evaporation_diff(w,.false.,inputs=inputs)
            di=reshape([inputs%dEvap1A(iEffPpt),inputs%dEvap1B(iEffPpt),inputs%dEvap(iEffPpt),inputs%dEvap2(iEffPpt), &
                        inputs%dEvap1A(iPet),inputs%dEvap1B(iPet),inputs%dEvap(iPet),inputs%dEvap2(iPet)],[4,2])
            if(any(rows(s)/=42._wp).or.any(rows(a)/=42._wp)) error stop 'input request'
            call evaporation_diff(w,.true.,idx,dc,inputs)
            if(any(row(w%step%flux)/=y).or.any(rows(s)/=ds).or.any(rows(a)/=dp)) error stop 'joint request'
            if(any(inputs%dEvap1A/=di(1,:)).or.any(inputs%dEvap1B/=di(2,:)).or. &
               any(inputs%dEvap/=di(3,:)).or.any(inputs%dEvap2/=di(4,:))) error stop 'joint inputs'
          end associate
          z=cmplx([x,p,3._wp,pet],0._wp,wp)
          call reference(list,z,ref)
          call compare(y,real(ref,wp),1,0)
          do j=1,size(z)
            trial=z
            trial(j)=trial(j)+cmplx(0._wp,h,wp)
            call reference(list,trial,ref)
            if(j<=NSTATE)then
              call compare(ds(:,j),aimag(ref)/h,2,j)
            else if(j<=NSTATE+size(p))then
              call compare(dp(:,j-NSTATE),aimag(ref)/h,3,j-NSTATE)
            else
              col=j-NSTATE-size(p)
              call compare(di(:,col),aimag(ref)/h,4,col)
            endif
            entries=entries+4
          enddo
          cases=cases+1
        enddo
      enddo
    enddo
  end subroutine check

  subroutine reference(list,z,q)
    type(par_id), intent(in) :: list(:)
    complex(wp), intent(in) :: z(:)
    complex(wp), intent(out) :: q(4)
    complex(wp) :: m1,m2,f,b,r,pet,a1,a2,lower,first,second,rate,remaining
    integer :: j
    b=0
    r=1
    do j=1,size(list)
      select case(list(j)%parname)
      case('MAXWATR_1'); m1=z(NSTATE+j)
      case('MAXWATR_2'); m2=z(NSTATE+j)
      case('FRACTEN'); f=z(NSTATE+j)
      case('FRCHZNE'); b=z(NSTATE+j)
      case('RTFRAC1'); r=z(NSTATE+j)
      end select
    enddo
    pet=z(size(z))
    a1=m1*f
    a2=m2*f
    lower=0
    second=0
    do j=1,NSTATE
      select case(CSTATE(j)%iSNAME)
      case(iopt_WATR_1,iopt_TENS_1); first=fraction(z(j)/a1)
      case(iopt_TENS1A); first=fraction(z(j)/(a1*b))
      case(iopt_TENS1B); second=fraction(z(j)/(a1*(1-b)))
      case(iopt_TENS_2); lower=z(j)/a2
      case(iopt_WATR_2)
        if(SMODL%iARCH2==iopt_fixedsiz_2)then
          ! Select the analytic continuation of the tension branch at equality.
          lower=1
          if(real(z(j),wp)<=real(a2,wp)) lower=z(j)/a2
        endif
      end select
    enddo
    if(SMODL%iESOIL==iopt_sequential)then
      rate=pet*first
      remaining=pet*(1-first)
    else
      rate=pet*r*first
      remaining=pet*(1-r)
    endif
    q=0
    if(SMODL%iARCH1==iopt_tension2_1)then
      q(1)=rate
      q(2)=remaining*second
      q(3)=q(1)+q(2)
    else
      q(3)=rate
      q(4)=remaining*lower
    endif
  end subroutine reference

  function fraction(x) result(y)
    complex(wp), intent(in) :: x
    complex(wp) :: y
    y=1-(1-x+sqrt((1-x)**2+evap_eps))/(1+sqrt(1+evap_eps))
  end function fraction

  subroutine poison(a)
    type(fluxes), intent(inout) :: a(:)
    a%EVAP_1A=42
    a%EVAP_1B=42
    a%EVAP_1=42
    a%EVAP_2=42
  end subroutine poison

  function row(a) result(y)
    type(fluxes), intent(in) :: a
    real(wp) :: y(4)
    y=[a%EVAP_1A,a%EVAP_1B,a%EVAP_1,a%EVAP_2]
  end function row

  function rows(a) result(y)
    type(fluxes), intent(in) :: a(:)
    real(wp) :: y(4,size(a))
    integer :: j
    do j=1,size(a)
      y(:,j)=row(a(j))
    enddo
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
      error stop 'evaporation comparison'
    endif
    worst(group)=max(worst(group),err)
  end subroutine compare
end program soil_evaporation_unit
