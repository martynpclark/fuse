! Fixed-storage partials of both the reference rate and instantaneous baseflow.
program topmodel_baseflow_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp, i4b
  use model_defn, only: SMODL, NSTATE
  use model_defnames
  use multiparam, only: MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use par_derive_module, only: par_derive, soilParDeriv, nParSoil
  use assign_stt_module, only: assign_stt
  use q_baseflow_diff_module, only: q_baseflow_diff
  use smoothers, only: power_eps
  implicit none

  integer, parameter :: np=12, col(*)=[9,2,3,5]
  integer, parameter :: modes(*)=[iopt_topmodel_q,iopt_direct_qbs]
  integer, parameter :: runoff(*)=[iopt_tmdl_param,iopt_arno_x_vic,iopt_prms_varnt]
  real(wp), parameter :: means(*)=[3.2_wp,7._wp], powers(*)=[1._wp,1.5_wp,5._wp], rates(*)=[0._wp,3._wp]
  real(wp), parameter :: ratios(*)=[0._wp,1.e-10_wp,power_eps,10._wp*power_eps,.25_wp,1._wp,1.5_wp,4._wp]
  type(fuse_work) :: work
  type(par_id) :: names(np)
  integer(i4b) :: idx(nParSoil), ierr
  integer :: i,j,k,m,r,t,cases
  character(256) :: message
  real(wp) :: worst(2)

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  if(NSTATE/=2) error stop 'expected two soil states'
  allocate(work%adj%df_dPar(np),work%adj%df_dS(NSTATE))
  MPARAM%MAXWATR_1=200._wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%FRACTEN=.5_wp
  names%parname=[character(9) :: 'RFERR_MLT','QB_POWR','MAXWATR_2','FRACTEN','BASERTE','TIMEDELAY', &
                                 'PERCEXP','MAXWATR_1','LOGLAMB','PERCRTE','AXV_BEXP','SAREAMAX']
  cases=0
  worst=0._wp
  do m=1,size(modes)
    SMODL%iQBSAT=modes(m)
    do r=1,size(runoff)
      SMODL%iQSURF=runoff(r)
      do i=1,size(means)
        do j=1,size(powers)
          do k=1,size(rates)
            do t=1,size(ratios)
              call check([means(i),powers(j),400._wp,rates(k)],400._wp*ratios(t))
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,i0,a,2es12.3)', 'topmodel_baseflow_unit PASS cases=',cases,', max scaled errors (QBSAT,QBASE_2)=',worst
contains
  subroutine setup(x)
    real(wp), intent(in) :: x(4)
    MPARAM%LOGLAMB=x(1)
    MPARAM%QB_POWR=x(2)
    MPARAM%MAXWATR_2=x(3)
    MPARAM%BASERTE=x(4)
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
  end subroutine setup

  function values() result(y)
    real(wp) :: y(2)
    y=[work%par%param_derive%QBSAT,work%step%flux%QBASE_2]
  end function values

  subroutine check(x,w)
    real(wp), intent(in) :: x(4),w
    real(wp) :: y(2), d(2,np), dq0(np), dtens(np), ds(2), h, trial(4), f(2,4), fd(2), err(2), scale(2)
    integer, parameter :: centered(4)=[-2,-1,1,2], forward(4)=[1,2,3,4]
    integer :: a,b,l,offset(4)
    logical :: boundary

    call setup(x)
    call soilParDeriv(work%par,names,idx,dtens,dq0,ierr,message)
    if(ierr/=0) error stop 'soilParDeriv'
    work%step%state1%WATR_2=w
    work%adj%df_dPar%QSURF=11._wp
    work%adj%df_dPar%EFF_PPT=13._wp
    work%adj%df_dPar%QBASE_2=42._wp
    work%adj%df_dS%QBASE_2=0._wp
    call q_baseflow_diff(work,.true.)
    y=values()
    ds=work%adj%df_dS%QBASE_2
    if(any(work%adj%df_dPar%QBASE_2/=42._wp)) error stop 'unrequested partials'
    work%adj%df_dS%QBASE_2=42._wp
    call q_baseflow_diff(work,parIndex=idx,dQbsat_dPar=dq0)
    if(any(work%adj%df_dS%QBASE_2/=42._wp)) error stop 'state workspace changed'
    d(1,:)=dq0
    d(2,:)=work%adj%df_dPar%QBASE_2
    work%adj%df_dS%QBASE_2=0._wp
    call q_baseflow_diff(work,.true.,idx,dq0)
    if(any(values()/=y).or.any(work%adj%df_dS%QBASE_2/=ds)) error stop 'forward or state result changed'
    if(any(work%adj%df_dPar%QBASE_2/=d(2,:))) error stop 'joint request'
    if(any(work%adj%df_dPar%QSURF/=11._wp).or.any(work%adj%df_dPar%EFF_PPT/=13._wp)) error stop 'other flux changed'
    do a=1,np
      if(any(a==col)) cycle
      if(any(d(:,a)/=0._wp)) error stop 'inactive column'
    enddo
    if(w==0._wp.and.any(d(2,:)/=0._wp)) error stop 'dry groundwater'
    if(w==x(3).and.y(2)/=y(1)) error stop 'reference rate'
    if(SMODL%iQBSAT==iopt_direct_qbs)then
      if(dq0(5)/=1._wp.or.any(dq0(col(1:3))/=0._wp).or.d(2,9)/=0._wp) error stop 'direct reference'
    endif

    ! Perturb physical parameters, rebuilding QBSAT each time and keeping WATR_2 fixed.
    ! Use fourth-order one-sided differences at the two parameter lower bounds.
    do b=1,4
      a=col(b)
      h=5.e-5_wp*max(1._wp,x(b))
      boundary=(b==2.and.x(b)==1._wp).or.(b==4.and.x(b)==0._wp)
      offset=merge(forward,centered,boundary)
      do l=1,4
        trial=x
        trial(b)=x(b)+offset(l)*h
        call setup(trial)
        call q_baseflow_diff(work)
        f(:,l)=values()
      enddo
      if(boundary)then
        fd=(48*(f(:,1)-y)-36*(f(:,2)-y)+16*(f(:,3)-y)-3*(f(:,4)-y))/(12*h)
      else
        fd=(8*(f(:,3)-f(:,2))-(f(:,4)-f(:,1)))/(12*h)
      endif
      ! Scale by the local flux per parameter scale to resolve very small rates.
      scale=max(1.e-100_wp,abs(y)/max(1._wp,x(b)),abs(d(:,a)),abs(fd))
      err=abs(d(:,a)-fd)/scale
      if(.not.all(ieee_is_finite(err)).or.any(err>1.e-8_wp))then
        print *, 'mode, runoff, x, w, column',m,r,x,w,a
        print *, 'analytical, numerical, scaled errors',d(:,a),fd,err
        error stop 'baseflow parameter partial'
      endif
      worst=max(worst,err)
    enddo
    cases=cases+1
  end subroutine check
end program topmodel_baseflow_unit
