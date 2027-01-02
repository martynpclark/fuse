! Instantaneous evaporation and percolation partials at fixed WATR_1 and PET.
program evap_percolation_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp, i4b
  use model_defn, only: SMODL, NSTATE
  use model_defnames
  use multiparam, only: MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use par_derive_module, only: par_derive, soilParDeriv, nParSoil
  use assign_stt_module, only: assign_stt
  use evap_upper_diff_module, only: evap_upper_diff
  use evap_lower_diff_module, only: evap_lower_diff
  use qpercolate_diff_module, only: qpercolate_diff
  use smoothers, only: power_eps
  implicit none

  integer, parameter :: np=12, col(*)=[8,4,10,7]
  integer, parameter :: modes(*)=[iopt_direct_qbs,iopt_topmodel_q]
  integer, parameter :: runoff(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  real(wp), parameter :: fractions(*)=[.25_wp,.75_wp], powers(*)=[.4_wp,1._wp,2.5_wp]
  real(wp), parameter :: rates(*)=[0._wp,12._wp], pet(*)=[0._wp,5._wp]
  type(fuse_work) :: work
  type(par_id) :: names(np)
  integer(i4b) :: idx(nParSoil), ierr
  integer :: i,j,k,m,r,t,l,cases
  character(256) :: message
  real(wp) :: worst(2), frac, ratios(12), params(4), dtens(np), dq0(np)

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  if(NSTATE/=2) error stop 'expected two soil states'
  allocate(work%adj%df_dPar(np),work%adj%df_dS(NSTATE))
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%QB_POWR=2._wp
  MPARAM%LOGLAMB=5._wp
  MPARAM%BASERTE=3._wp
  MPARAM%AXV_BEXP=.25_wp
  MPARAM%SAREAMAX=.5_wp
  names%parname=[character(9) :: 'RFERR_MLT','QB_POWR','MAXWATR_2','FRACTEN','BASERTE','TIMEDELAY', &
                                 'PERCEXP','MAXWATR_1','LOGLAMB','PERCRTE','AXV_BEXP','SAREAMAX']
  cases=0
  worst=0._wp
  do m=1,size(modes)
    SMODL%iQBSAT=modes(m)
    do r=1,size(runoff)
      SMODL%iQSURF=runoff(r)
      do i=1,size(fractions)
        frac=fractions(i)
        ratios=[0._wp,1.e-10_wp,power_eps,10*power_eps,.5_wp*frac,.998_wp*frac,.9999_wp*frac, &
                frac,1.0001_wp*frac,1.002_wp*frac,.95_wp,1._wp]
        do j=1,size(powers)
          do k=1,size(rates)
            params=[256._wp,frac,rates(k),powers(j)]
            call setup(params)
            call soilParDeriv(work%par,names,idx,dtens,dq0,ierr,message)
            if(ierr/=0) error stop 'soilParDeriv'
            do t=1,size(pet)
              do l=1,size(ratios)
                call check(params,params(1)*ratios(l),pet(t))
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,i0,a,2es12.3)', 'evap_percolation_unit PASS cases=',cases,', max scaled errors (EVAP_1,QPERC_12)=',worst
contains
  subroutine setup(x)
    real(wp), intent(in) :: x(4)
    MPARAM%MAXWATR_1=x(1)
    MPARAM%FRACTEN=x(2)
    MPARAM%PERCRTE=x(3)
    MPARAM%PERCEXP=x(4)
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
  end subroutine setup

  function values() result(y)
    real(wp) :: y(2)
    y=[work%step%flux%EVAP_1,work%step%flux%QPERC_12]
  end function values

  subroutine check(x,w,p)
    real(wp), intent(in) :: x(4),w,p
    real(wp) :: y(2),d(2,np),ds(2,2),trial(4),f(2,4),fd(2),err(2),h,scale(2)
    integer :: a,b,s,offset(4)

    call setup(x)
    work%step%state1%WATR_1=w
    work%step%force%PET=p
    associate(df=>work%adj%df_dPar,dx=>work%adj%df_dS)
      df%EVAP_1=42._wp
      df%EVAP_1A=42._wp
      df%EVAP_1B=42._wp
      df%EVAP_2=42._wp
      df%QPERC_12=42._wp
      df%EFF_PPT=13._wp
      df%QSURF=11._wp
      df%QBASE_2=9._wp
      dx%EVAP_1=0._wp
      dx%QPERC_12=0._wp
      call evap_upper_diff(work,.true.)
      call evap_lower_diff(work,.true.)
      call qpercolate_diff(work,.true.)
      y=values()
      ds(1,:)=dx%EVAP_1
      ds(2,:)=dx%QPERC_12
      if(any(df%EVAP_1/=42._wp).or.any(df%QPERC_12/=42._wp).or.any(df%EVAP_2/=42._wp)) error stop 'unrequested partials'
      dx%EVAP_1=42._wp
      dx%QPERC_12=42._wp
      call evap_upper_diff(work,dMaxTens1_dPar=dtens)
      call evap_lower_diff(work,want_dpar=.true.)
      call qpercolate_diff(work,parIndex=idx)
      if(any(dx%EVAP_1/=42._wp).or.any(dx%QPERC_12/=42._wp)) error stop 'state workspace changed'
      if(any(values()/=y)) error stop 'parameter request changed flux'
      d(1,:)=df%EVAP_1
      d(2,:)=df%QPERC_12
      dx%EVAP_1=0._wp
      dx%QPERC_12=0._wp
      call evap_upper_diff(work,.true.,dtens)
      call evap_lower_diff(work,.true.,.true.)
      call qpercolate_diff(work,.true.,idx)
      if(any(values()/=y).or.any(dx%EVAP_1/=ds(1,:)).or.any(dx%QPERC_12/=ds(2,:))) error stop 'joint request changed state'
      if(any(df%EVAP_1/=d(1,:)).or.any(df%QPERC_12/=d(2,:))) error stop 'joint request changed partials'
      if(any(df%EVAP_1A/=0._wp).or.any(df%EVAP_1B/=0._wp).or.any(df%EVAP_2/=0._wp)) error stop 'inactive evaporation'
      if(any(df%EFF_PPT/=13._wp).or.any(df%QSURF/=11._wp).or.any(df%QBASE_2/=9._wp)) error stop 'other flux changed'
    end associate
    do a=1,np
      if(all(a/=col(1:2)).and.d(1,a)/=0._wp) error stop 'inactive evaporation column'
      if(all(a/=col([1,3,4])).and.d(2,a)/=0._wp) error stop 'inactive percolation column'
    enddo
    if(w==0._wp.and.any(d/=0._wp)) error stop 'dry storage'
    if(p==0._wp.and.any(d(1,:)/=0._wp)) error stop 'zero PET'
    if(w==x(1).and.(d(2,10)/=1._wp.or.d(2,7)/=0._wp)) error stop 'percolation at capacity'

    ! Rebuild the tension capacity at each perturbation. Keep storage in mm fixed.
    ! Fourth-order forward differences at zero rate and full storage, centred elsewhere.
    do b=1,4
      a=col(b)
      h=max(1._wp,x(b))*2._wp**(-18)
      offset=[-2,-1,1,2]
      if((b==1.and.x(1)-2*h<w).or.(b==3.and.x(3)==0._wp)) offset=[1,2,3,4]
      do s=1,4
        trial=x
        trial(b)=x(b)+offset(s)*h
        call setup(trial)
        call evap_upper_diff(work)
        call qpercolate_diff(work)
        f(:,s)=values()
      enddo
      if(offset(1)==1)then
        fd=(48*(f(:,1)-y)-36*(f(:,2)-y)+16*(f(:,3)-y)-3*(f(:,4)-y))/(12*h)
      else
        fd=(8*(f(:,3)-f(:,2))-(f(:,4)-f(:,1)))/(12*h)
      endif
      scale=max(1.e-100_wp,abs(y)/max(1._wp,x(b)),abs(d(:,a)),abs(fd))
      err=abs(d(:,a)-fd)/scale
      if(.not.all(ieee_is_finite(err)).or.any(err>1.e-8_wp))then
        print *, 'mode, runoff, x, w, PET, column',m,r,x,w,p,a
        print *, 'analytical, numerical, scaled errors',d(:,a),fd,err
        error stop 'evaporation or percolation parameter partial'
      endif
      worst=max(worst,err)
    enddo
    cases=cases+1
  end subroutine check
end program evap_percolation_unit
