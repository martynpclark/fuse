! Instantaneous TOPMODEL partials at fixed storage and effective precipitation.
program topmodel_runoff_unit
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
  implicit none
  integer, parameter :: np=11, modes(*)=[iopt_direct_qbs,iopt_topmodel_q]
  real(wp), parameter :: means(*)=[3.2_wp,5._wp,7._wp], powers(*)=[1.1_wp,2._wp,5._wp]
  real(wp), parameter :: rain(*)=[0._wp,17._wp]
  type(fuse_work) :: work
  type(par_id) :: names(np)
  integer(i4b) :: idx(nParSoil), ierr
  integer :: i,j,k,m,r,cases
  character(256) :: message
  real(wp) :: x(4), sat, storage(8), worst

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQSURF=iopt_tmdl_param
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  allocate(work%adj%df_dPar(np),work%adj%df_dS(NSTATE))
  MPARAM%MAXWATR_1=200._wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%FRACTEN=.5_wp
  names%parname=[character(9) :: 'RFERR_MLT','QB_POWR','MAXWATR_2','FRACTEN','BASERTE','TIMEDELAY', &
                                 'PERCEXP','MAXWATR_1','LOGLAMB','PERCRTE','TISHAPE']
  cases=0
  worst=0._wp
  do m=1,size(modes)
    SMODL%iQBSAT=modes(m)
    names(11)%parname='LOGLAMB'
    call soilParIndex(names,idx,ierr,message)
    if(ierr==0) error stop 'duplicate LOGLAMB'
    names(11)%parname='TISHAPE'
    call soilParIndex(names,idx,ierr,message)
    if(ierr/=0 .or. any(idx(:10)/=[8,3,4,0,10,7,5,2,0,9]).or.any(idx(11:)/=0)) error stop 'soil parameter map'
    do i=1,size(means)
      do j=1,size(powers)
        x=[means(i),powers(j),400._wp,3._wp]
        call setup(x)
        sat=x(3)*work%par%param_derive%POWLAMB/exp(3._wp/x(2))
        storage=[0._wp,1.e-10_wp,100._wp,400._wp,500._wp,.999_wp*sat,1.001_wp*sat,2._wp*sat]
        do r=1,size(rain)
          do k=1,size(storage)
            call check(storage(k),rain(r))
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,i0,a,es11.3)', 'topmodel_runoff_unit PASS cases=',cases,', max scaled error=',worst
contains
  subroutine setup(v)
    real(wp), intent(in) :: v(4)
    MPARAM%LOGLAMB=v(1)
    MPARAM%QB_POWR=v(2)
    MPARAM%MAXWATR_2=v(3)
    MPARAM%BASERTE=v(4)
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
  end subroutine setup

  function values() result(y)
    real(wp) :: y(3)
    y=[work%par%param_derive%POWLAMB,work%step%flux%SATAREA,work%step%flux%QSURF]
  end function values

  subroutine check(w,p)
    real(wp), intent(in) :: w,p
    integer, parameter :: col(4)=[9,2,3,5]
    real(wp) :: y(3),trial(4),fd(3,2),d(3,np),h,err(3),ds(2)
    integer :: a,b,level

    call setup(x)
    work%step%state1%WATR_2=w
    work%step%flux%EFF_PPT=p
    work%adj%df_dPar%SATAREA=42._wp
    work%adj%df_dPar%QSURF=42._wp
    work%adj%df_dPar%EFF_PPT=13._wp
    call qsatexcess_diff(work,.true.)
    y=values()
    ds=work%adj%df_dS%QSURF
    if(any(work%adj%df_dPar%QSURF/=42._wp)) error stop 'unrequested partials'
    work%adj%df_dS%QSURF=42._wp
    call qsatexcess_diff(work,parIndex=idx)
    if(any(work%adj%df_dS%QSURF/=42._wp)) error stop 'state partials overwritten'
    d=0._wp
    d(1,9)=work%par%dPowLamb_dLogLamb
    d(1,2)=work%par%dPowLamb_dQbPowr
    d(2,:)=work%adj%df_dPar%SATAREA
    d(3,:)=work%adj%df_dPar%QSURF
    call qsatexcess_diff(work,.true.,idx)
    if(any(values()/=y).or.any(ds/=work%adj%df_dS%QSURF)) error stop 'forward or state result changed'
    if(any(work%adj%df_dPar%EFF_PPT/=13._wp)) error stop 'snow sensitivities changed'
    if(any(d(2,:)/=work%adj%df_dPar%SATAREA).or.any(d(3,:)/=work%adj%df_dPar%QSURF)) error stop 'joint request'
    if(any(d(3,:)/=p*d(2,:))) error stop 'precipitation scaling'
    if(w==0._wp.or.w>=sat)then
      if(any(d(2:3,:)/=0._wp)) error stop 'limiting derivatives'
    endif
    do a=1,np
      if(any(a==col(1:3))) cycle
      if(any(d(:,a)/=0._wp)) error stop 'inactive column'
    enddo

    ! Recompute the moment for each perturbation. Never rescale w with MAXWATR_2.
    do b=1,4
      ! Richardson extrapolation removes the leading central-difference error.
      do level=1,2
        h=3.e-5_wp*x(b)/level
        trial=x
        trial(b)=x(b)-h
        call setup(trial)
        call qsatexcess_diff(work)
        fd(:,level)=values()
        trial(b)=x(b)+h
        call setup(trial)
        call qsatexcess_diff(work)
        fd(:,level)=(values()-fd(:,level))/(2._wp*h)
      enddo
      err=abs(d(:,col(b))-(4._wp*fd(:,2)-fd(:,1))/3._wp)/max(1._wp,abs(d(:,col(b))))
      if(.not.all(ieee_is_finite(err)).or.any(err>1.e-8_wp))then
        print *, 'parameters, w, p, column, errors',x,w,p,col(b),err
        error stop 'TOPMODEL derivative mismatch'
      endif
      worst=max(worst,maxval(err))
    enddo
    cases=cases+1
  end subroutine check
end program topmodel_runoff_unit
