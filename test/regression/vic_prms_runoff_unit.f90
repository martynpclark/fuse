! Verify saturated area and runoff at fixed physical storage and effective precipitation.
program vic_prms_runoff_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp, i4b
  use model_defn, only: SMODL, NSTATE
  use model_defnames
  use multiparam, only: MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use par_derive_module, only: par_derive, soilParIndex, nParSoil
  use assign_stt_module, only: assign_stt
  use qsatexcess_diff_module, only: qsatexcess_diff
  use smoothers, only: power_eps
  implicit none

  integer, parameter :: np=12, col(*)=[8,11,4,12]
  integer, parameter :: modes(*)=[iopt_direct_qbs,iopt_topmodel_q]
  real(wp), parameter :: powers(*)=[.2_wp,1._wp,1.5_wp], fractions(*)=[.25_wp,.75_wp]
  real(wp), parameter :: maxima(*)=[0._wp,.6_wp,1._wp], rain(*)=[0._wp,17._wp]
  real(wp), parameter :: vic(*)=[0._wp,1.e-8_wp,.25_wp,.75_wp,.99_wp,1._wp-10*power_eps, &
                                 1._wp-power_eps,1._wp-.1_wp*power_eps,1._wp]
  type(fuse_work) :: work
  type(par_id) :: names(np)
  integer(i4b) :: idx(nParSoil), ierr
  integer :: i,j,k,m,r,cases(2)
  character(256) :: message
  real(wp) :: worst(2),prms(9),frac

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
  names%parname=[character(9) :: 'RFERR_MLT','QB_POWR','MAXWATR_2','FRACTEN','BASERTE','TIMEDELAY', &
                                 'PERCEXP','MAXWATR_1','LOGLAMB','PERCRTE','AXV_BEXP','SAREAMAX']
  cases=0
  worst=0._wp
  do m=1,size(modes)
    SMODL%iQBSAT=modes(m)
    do r=1,size(rain)
      SMODL%iQSURF=iopt_arno_x_vic
      call soilParIndex(names,idx,ierr,message)
      if(ierr/=0) error stop 'VIC map'
      do i=1,size(powers)
        do k=1,size(vic)
          call check(1,[256._wp,powers(i),.5_wp,.6_wp],256._wp*vic(k),rain(r))
        enddo
      enddo
      SMODL%iQSURF=iopt_prms_varnt
      call soilParIndex(names,idx,ierr,message)
      if(ierr/=0) error stop 'PRMS map'
      do i=1,size(fractions)
        frac=fractions(i)
        prms=[0._wp,1.e-8_wp,.5_wp*frac,.998_wp*frac,.9999_wp*frac,frac,1.0001_wp*frac,1.002_wp*frac,1._wp]
        do j=1,size(maxima)
          do k=1,size(prms)
            call check(2,[256._wp,.2_wp,frac,maxima(j)],256._wp*prms(k),rain(r))
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,2i5,a,2es12.3)', 'vic_prms_runoff_unit PASS cases (VIC,PRMS)=',cases,', max scaled errors=',worst
contains
  subroutine setup(x)
    real(wp), intent(in) :: x(4)
    MPARAM%MAXWATR_1=x(1)
    MPARAM%AXV_BEXP=x(2)
    MPARAM%FRACTEN=x(3)
    MPARAM%SAREAMAX=x(4)
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
  end subroutine setup

  function values() result(y)
    real(wp) :: y(2)
    y=[work%step%flux%SATAREA,work%step%flux%QSURF]
  end function values

  subroutine check(option,x,w,p)
    integer, intent(in) :: option
    real(wp), intent(in) :: x(4),w,p
    real(wp) :: y(2),d(2,np),ds(2),trial(4),f(2,4),fd(2),err(2),h,expected
    integer :: a,b,l,offset(4)

    call setup(x)
    work%step%state1%WATR_1=w
    work%step%flux%EFF_PPT=p
    work%adj%df_dPar%SATAREA=42._wp
    work%adj%df_dPar%QSURF=42._wp
    work%adj%df_dPar%EFF_PPT=13._wp
    work%adj%df_dPar%QBASE_2=11._wp
    call qsatexcess_diff(work,.true.)
    y=values()
    ds=work%adj%df_dS%QSURF
    if(any(work%adj%df_dPar%QSURF/=42._wp)) error stop 'unexpected parameter request'
    work%adj%df_dS%QSURF=42._wp
    call qsatexcess_diff(work,parIndex=idx)
    if(any(work%adj%df_dS%QSURF/=42._wp)) error stop 'unexpected state request'
    d(1,:)=work%adj%df_dPar%SATAREA
    d(2,:)=work%adj%df_dPar%QSURF
    call qsatexcess_diff(work,.true.,idx)
    if(any(values()/=y).or.any(work%adj%df_dS%QSURF/=ds)) error stop 'forward or state result changed'
    if(any(d(1,:)/=work%adj%df_dPar%SATAREA).or.any(d(2,:)/=work%adj%df_dPar%QSURF)) error stop 'joint request'
    if(any(work%adj%df_dPar%EFF_PPT/=13._wp).or.any(work%adj%df_dPar%QBASE_2/=11._wp)) error stop 'other flux changed'
    if(any(d(2,:)/=p*d(1,:))) error stop 'precipitation scaling'
    if(w==0._wp.and.any(d/=0._wp)) error stop 'dry storage'
    do a=1,np
      if(option==1.and.any(a==col(1:2))) cycle
      if(option==2.and.any(a==col([1,3,4]))) cycle
      if(any(d(:,a)/=0._wp)) error stop 'inactive column'
    enddo
    if(option==1.and.w==x(1))then
      expected=-power_eps**(x(2)-1._wp)/x(1)
      if(abs(d(1,8)-expected)>1.e-12_wp*abs(expected).or.d(1,11)/=0._wp) error stop 'VIC capacity limit'
    endif

    ! Fourth-order differences. Resolve the narrow VIC transition and only
    ! increase capacity at full storage. Rebuild MAXTENS_1 for each trial.
    do b=1,4
      a=col(b)
      h=max(1._wp,x(b))*2._wp**(-17)
      if(option==1.and.b==1) h=x(1)*max(power_eps,1._wp-w/x(1))/128._wp
      offset=[-2,-1,1,2]
      if((b==1.and.x(1)-2*h<w).or.(b==4.and.x(4)==0._wp)) offset=[1,2,3,4]
      if(b==4.and.x(4)==1._wp) offset=[1,2,3,4]
      if(b==4.and.x(4)==1._wp) h=-h
      do l=1,4
        trial=x
        trial(b)=x(b)+offset(l)*h
        call setup(trial)
        call qsatexcess_diff(work)
        f(:,l)=values()
      enddo
      if(offset(1)==1)then
        fd=(48*(f(:,1)-y)-36*(f(:,2)-y)+16*(f(:,3)-y)-3*(f(:,4)-y))/(12*h)
      else
        fd=(8*(f(:,3)-f(:,2))-(f(:,4)-f(:,1)))/(12*h)
      endif
      err=abs(d(:,a)-fd)/max(1._wp,abs(d(:,a)))
      if(.not.all(ieee_is_finite(err)).or.any(err>2.e-7_wp))then
        print *, 'option, x, w, p, column',option,x,w,p,a
        print *, 'analytical, numerical, scaled errors',d(:,a),fd,err
        error stop 'runoff parameter partial'
      endif
      worst(option)=max(worst(option),maxval(err))
    enddo
    cases(option)=cases(option)+1
  end subroutine check
end program vic_prms_runoff_unit
