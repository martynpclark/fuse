! Instantaneous net balances, runoff supplied to routing and their partials.
program soil_net_flux_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp, i4b
  use model_defn, only: SMODL, nState, cState
  use model_defnames
  use multiparam, only: MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use assign_stt_module, only: assign_stt
  use par_derive_module, only: par_derive
  use soil_evaluate_module
  implicit none

  integer, parameter :: np=12
  integer, parameter :: surface(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  integer, parameter :: reference(*)=[iopt_direct_qbs,iopt_topmodel_q]
  real(wp), parameter :: upper(*)=[0._wp,.5_wp,.949_wp,.95_wp,.951_wp,.975_wp,.999_wp,1._wp]
  real(wp), parameter :: lower(*)=[0._wp,1._wp,8._wp]
  real(wp), parameter :: rain(*)=[0._wp,0._wp,35._wp,100._wp], pet(*)=[0._wp,5._wp,0._wp,4._wp]
  ! Physical parameters in deliberately shuffled list order. Columns 1 and 6 are external.
  real(wp), parameter :: base(np)=[1._wp,2._wp,400._wp,.5_wp,5._wp,1._wp,1.5_wp,200._wp,5._wp, &
                                    12._wp,.4_wp,.6_wp]
  type(par_id) :: names(np)
  type(fuse_work) :: work
  type(soilParPartials) :: par
  type(soilInputPartials) :: inputs
  integer(i4b) :: ierr
  integer :: i,j,k,m,r,cases
  character(256) :: message
  real(wp) :: worst(3),balance

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  if(nState/=2) error stop 'expected two states'
  allocate(work%adj%df_dPar(np),work%adj%df_dS(2))
  names%parname=[character(9) :: 'RFERR_MLT','QB_POWR','MAXWATR_2','FRACTEN','BASERTE','TIMEDELAY', &
                                 'PERCEXP','MAXWATR_1','LOGLAMB','PERCRTE','AXV_BEXP','SAREAMAX']
  cases=0
  worst=0._wp
  balance=0._wp
  do r=1,size(surface)
    SMODL%iQSURF=surface(r)
    do m=1,size(reference)
      SMODL%iQBSAT=reference(m)
      call setup(base)
      call prepareSoilPartials(work,names,par,ierr,message)
      if(ierr/=0) error stop 'parameter setup'
      do k=1,size(rain)
        do j=1,size(lower)
          do i=1,size(upper)
            call check([upper(i)*base(8),lower(j)*base(3)],[rain(k),pet(k)])
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,i0,a,3es11.3,a,es11.3)', 'soil_net_flux_unit PASS cases=',cases, &
    ', max scaled errors (parameter,input,state)=',worst,', balance=',balance

contains
  subroutine setup(v)
    real(wp), intent(in) :: v(np)
    MPARAM%QB_POWR=v(2)
    MPARAM%MAXWATR_2=v(3)
    MPARAM%FRACTEN=v(4)
    MPARAM%BASERTE=v(5)
    MPARAM%PERCEXP=v(7)
    MPARAM%MAXWATR_1=v(8)
    MPARAM%LOGLAMB=v(9)
    MPARAM%PERCRTE=v(10)
    MPARAM%AXV_BEXP=v(11)
    MPARAM%SAREAMAX=v(12)
    MPARAM%FRCHZNE=.4_wp
    MPARAM%FPRIMQB=.35_wp
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0) error stop 'par_derive'
  end subroutine setup

  function values(g) result(y)
    real(wp), intent(in) :: g(2)
    real(wp) :: y(6)
    associate(f=>work%step%flux)
      y=[g,f%QSURF+f%OFLOW_1+f%QBASE_2,f%OFLOW_1,f%QSURF,f%EVAP_1]
    end associate
  end function values

  subroutine check(x,u)
    real(wp), intent(in) :: x(2),u(2)
    real(wp) :: g(2),jac(2,2),ds(2),y(6),dp(6,np),du(6,2),dx(6,2),jac0(2,2)
    integer :: a

    call setup(base)
    work%step%flux%EFF_PPT=u(1)
    work%step%force%PET=u(2)
    associate(df=>work%adj%df_dPar,fs=>work%adj%df_dS)
      df%EFF_PPT=13._wp
      df%OFLOW_1=42._wp
      df%QINTF_1=42._wp
      df%OFLOW_2=42._wp
      call evaluate_soil(work,x,g,jac0)
      y=values(g)
      call evaluate_soil(work,x,g,inputs=inputs)
      if(any(df%OFLOW_1/=42._wp).or.any(values(g)/=y)) error stop 'input-only request'
      du(1:2,:)=inputs%dG
      du(3,:)=inputs%dRunoff
      du(4,:)=inputs%dOflow
      du(5,:)=inputs%dQsurf
      du(6,:)=inputs%dEvap
      fs%OFLOW_1=42._wp
      call evaluate_soil(work,x,g,par=par)
      if(any(fs%OFLOW_1/=42._wp).or.any(values(g)/=y)) error stop 'parameter-only request'
      dp(1:2,:)=par%dG_dPar
      dp(3,:)=par%dRunoff_dPar
      dp(4,:)=df%OFLOW_1
      dp(5,:)=df%QSURF
      dp(6,:)=df%EVAP_1
      call evaluate_soil(work,x,g,jac,par,inputs,ds)
      if(any(values(g)/=y).or.any(jac/=jac0)) error stop 'joint request changed forward or state result'
      if(any(par%dG_dPar/=dp(1:2,:)).or.any(par%dRunoff_dPar/=dp(3,:))) error stop 'joint parameter request'
      if(any(inputs%dG/=du(1:2,:)).or.any(inputs%dRunoff/=du(3,:))) error stop 'joint input request'
      if(any(df%EFF_PPT/=13._wp).or.any(dp(:,[1,6])/=0._wp)) error stop 'forcing derivative leakage'
      if(any(df%QINTF_1/=0._wp).or.any(df%OFLOW_2/=0._wp)) error stop 'inactive flux'
      dx(1:2,:)=jac
      dx(3,:)=ds
      dx(4,:)=fs%OFLOW_1
      dx(5,:)=fs%QSURF
      dx(6,:)=fs%EVAP_1
    end associate
    call conserve(y,u(1))
    do a=1,np
      call conserve(dp(:,a),0._wp)
    enddo
    do a=1,2
      call conserve(dx(:,a),0._wp)
      call conserve(du(:,a),merge(1._wp,0._wp,a==iEffPpt))
    enddo
    if(x(1)<=.95_wp*base(8).or.r==1)then
      if(y(4)/=0._wp.or.any(dp(4,:)/=0._wp).or.any(du(4,:)/=0._wp)) error stop 'inactive overflow'
    else if(x(1)==base(8))then
      if(any(dp(4,:)+dp(5,:)/=0._wp).or.any(dx(4,:)+dx(5,:)/=0._wp)) error stop 'capacity cancellation'
      if(du(1,iEffPpt)/=0._wp.or.du(3,iEffPpt)/=1._wp) error stop 'full store precipitation'
    endif
    if(i==6.and.j==2.and.k==4)then
      cState(1:2)=cState(2:1:-1)
      call evaluate_soil(work,x(2:1:-1),g,par=par,inputs=inputs)
      cState(1:2)=cState(2:1:-1)
      if(any(par%dG_dPar/=dp(2:1:-1,:)).or.any(inputs%dG/=du(2:1:-1,:))) error stop 'state row ordering'
    endif
    do a=1,np
      if(a==1.or.a==6) cycle
      call difference(x,u,y,1,a,dp(:,a))
    enddo
    do a=1,2
      call difference(x,u,y,2,a,du(:,a))
      call difference(x,u,y,3,a,dx(:,a))
    enddo
    cases=cases+1
  end subroutine check

  subroutine conserve(v,source)
    real(wp), intent(in) :: v(6),source
    real(wp) :: residual
    residual=abs(sum(v(1:3))+v(6)-source)/max(1._wp,maxval(abs(v)))
    if(.not.ieee_is_finite(residual).or.residual>1.e-12_wp) error stop 'water balance'
    balance=max(balance,residual)
  end subroutine conserve

  subroutine difference(x,u,y,group,a,analytic)
    real(wp), intent(in) :: x(2),u(2),y(6),analytic(6)
    integer, intent(in) :: group,a
    real(wp) :: h,v(np),xx(2),uu(2),g(2),f(6,4),fd(6),err(6)
    integer :: offset(4),s
    offset=[-2,-1,1,2]
    select case(group)
    case(1)
      h=base(a)*2._wp**(-18)
      if(a==8.and.x(1)==base(8)) offset=[1,2,3,4]
      if(a==8.and.x(1)>=.95_wp*base(8)) h=base(a)*2._wp**(-26)
    case(2)
      h=.125_wp
      if(u(a)==0._wp) offset=[1,2,3,4]
    case(3)
      h=base(merge(8,3,a==1))*2._wp**(-18)
      if(x(a)==0._wp) offset=[1,2,3,4]
      if(a==1.and.x(1)==0._wp) h=base(8)*2._wp**(-27)
      if(a==1.and.x(1)>=.95_wp*base(8)) h=base(8)*2._wp**(-26)
      if(a==1.and.x(1)==base(8))then
        offset=[1,2,3,4]
        h=-h
      endif
    end select
    do s=1,4
      v=base
      xx=x
      uu=u
      select case(group)
      case(1)
        v(a)=base(a)+offset(s)*h
      case(2)
        uu(a)=u(a)+offset(s)*h
      case(3)
        xx(a)=x(a)+offset(s)*h
      end select
      call setup(v)
      work%step%flux%EFF_PPT=uu(1)
      work%step%force%PET=uu(2)
      call evaluate_soil(work,xx,g)
      f(:,s)=values(g)
    enddo
    if(offset(1)==1)then
      fd=(48*(f(:,1)-y)-36*(f(:,2)-y)+16*(f(:,3)-y)-3*(f(:,4)-y))/(12*h)
    else
      fd=(8*(f(:,3)-f(:,2))-(f(:,4)-f(:,1)))/(12*h)
    endif
    err=abs(fd-analytic)/max(1._wp,abs(analytic))
    if(.not.all(ieee_is_finite(err)).or.maxval(err)>2.e-6_wp)then
      print *, 'option, reference, x, u, group, column',r,m,x,u,group,a
      print *, 'analytical',analytic
      print *, 'numerical ',fd
      print *, 'errors    ',err
      error stop 'finite difference'
    endif
    worst(group)=max(worst(group),maxval(err))
  end subroutine difference
end program soil_net_flux_unit
