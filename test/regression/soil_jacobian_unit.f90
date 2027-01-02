! Independent complex-step check of the two-store instantaneous FUSE equations.
! Only production() calls the soil evaluator. The reference uses no FUSE physics or derivatives.
program soil_jacobian_unit
  use nrtype, only: wp, i4b
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL, nState
  use model_defnames, only: iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param,iopt_direct_qbs, &
    iopt_topmodel_q,iopt_onestate_1,iopt_unlimpow_2,iopt_perc_w2sat,iopt_sequential,iopt_intflwnone
  use multiparam, only: MPARAM
  use multiparam_types, only: par_id
  use work_types, only: fuse_work
  use assign_stt_module, only: assign_stt
  use par_derive_module, only: par_derive
  use soil_evaluate_module
  implicit none
  integer, parameter :: np=10, nx=2+np+2, ny=9
  integer, parameter :: surface(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  integer, parameter :: reference(*)=[iopt_direct_qbs,iopt_topmodel_q]
  character(12), parameter :: col(0:nx)=[character(12) :: 'value','WATR_1','WATR_2','MAXWATR_1', &
    'MAXWATR_2','FRACTEN','AXV_BEXP','SAREAMAX','LOGLAMB','QB_POWR','BASERTE','PERCRTE','PERCEXP','EFF_PPT','PET']
  character(10), parameter :: row(ny)=[character(10) :: 'SATAREA','QSURF','EVAP_1','QPERC_12','QBASE_2', &
    'OFLOW_1','g1','g2','runoff']
  real(wp), parameter :: sets(np,3)=reshape([ &
    200._wp,400._wp,.5_wp,.4_wp,.6_wp,5._wp,2._wp,5._wp,12._wp,1.5_wp, &
    128._wp,320._wp,.75_wp,1.3_wp,.9_wp,7._wp,4.5_wp,38._wp,8._wp,.65_wp, &
    512._wp,800._wp,.25_wp,.8_wp,.35_wp,4._wp,1.25_wp,20._wp,3._wp,2.2_wp],[np,3])
  real(wp), parameter :: lower(*)=[0._wp,1.e-6_wp,.7_wp,1._wp,1.35_wp,8._wp]
  real(wp), parameter :: forcing(2,4)=reshape([0._wp,0._wp,0._wp,4._wp,18._wp,0._wp,73._wp,3._wp],[2,4])
  real(wp), parameter :: h=1.e-20_wp
  real(wp) :: upper(10),v(nx),actual(ny,0:nx),expected(ny,0:nx),worst(0:3),err(ny)
  complex(wp) :: z(nx)
  type(fuse_work) :: work
  type(soilParPartials) :: par
  type(par_id) :: names(np)
  integer :: r,m,k,i,j,l,c,b,idx,cases

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call assign_stt()
  if(nState/=2) error stop 'expected two states'
  allocate(work%adj%df_dPar(np),work%adj%df_dS(2))
  names%parname=col(3:12)
  cases=0
  worst=0._wp
  do r=1,size(surface)
    SMODL%iQSURF=surface(r)
    do m=1,size(reference)
      SMODL%iQBSAT=reference(m)
      do k=1,size(sets,2)
        v(3:12)=sets(:,k)
        upper=[0._wp,1.e-6_wp,v(5)-.001_wp,v(5),v(5)+.001_wp,.95_wp,.963_wp,.987_wp,.999999_wp,1._wp]
        do j=1,size(lower)
          do i=1,size(upper)
            v(1:2)=[upper(i),lower(j)]*v(3:4)
            do l=1,size(forcing,2)
              v(13:14)=forcing(:,l)
              call production(v,actual,i==1.and.j==1.and.l==1)
              expected(:,0)=real(model(cmplx(v,0._wp,wp),r,m),wp)
              do c=1,nx
                z=cmplx(v,0._wp,wp)
                z(c)=cmplx(v(c),h,wp)
                expected(:,c)=aimag(model(z,r,m))/h
              enddo
              do c=0,nx
                b=count(c>[0,2,12])
                err=abs(actual(:,c)-expected(:,c))/max(1._wp,abs(expected(:,c)))
                if(.not.all(ieee_is_finite(err)).or.any(err>2.e-10_wp))then
                  idx=maxloc(err,dim=1)
                  print *, 'surface, reference, set, state, forcing',r,m,k,v(1:2),v(13:14)
                  print *, row(idx),col(c),' production, reference, error',actual(idx,c),expected(idx,c),err(idx)
                  error stop 'soil Jacobian mismatch'
                endif
                worst(b)=max(worst(b),maxval(err))
              enddo
              cases=cases+1
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  print '(a,i0,a,i0,a,4es12.4)','soil_jacobian_unit PASS cases=',cases,', partials=',cases*nx*ny, &
    ', max scaled errors (value,state,parameter,input)=',worst

contains
  subroutine production(x,a,prepare)
    real(wp), intent(in) :: x(nx)
    real(wp), intent(out) :: a(ny,0:nx)
    logical, intent(in) :: prepare
    type(soilInputPartials) :: inputs
    real(wp) :: g(2),jac(2,2),ds(2)
    integer(i4b) :: ierr
    character(256) :: message
    if(prepare)then
      MPARAM%MAXWATR_1=x(3)
      MPARAM%MAXWATR_2=x(4)
      MPARAM%FRACTEN=x(5)
      MPARAM%AXV_BEXP=x(6)
      MPARAM%SAREAMAX=x(7)
      MPARAM%LOGLAMB=x(8)
      MPARAM%QB_POWR=x(9)
      MPARAM%BASERTE=x(10)
      MPARAM%PERCRTE=x(11)
      MPARAM%PERCEXP=x(12)
      MPARAM%FRCHZNE=.4_wp
      MPARAM%FPRIMQB=.35_wp
      work%par%param_adjust=MPARAM
      call par_derive(work%par,'differentiable',ierr,message)
      if(ierr/=0) error stop 'par_derive'
      call prepareSoilPartials(work,names,par,ierr,message)
      if(ierr/=0) error stop 'prepareSoilPartials'
    endif
    work%step%flux%EFF_PPT=x(13)
    work%step%force%PET=x(14)
    call evaluate_soil(work,x(1:2),g,jac,par,inputs,ds)
    associate(f=>work%step%flux,s=>work%adj%df_dS,p=>work%adj%df_dPar)
      a(:,0)=[f%SATAREA,f%QSURF,f%EVAP_1,f%QPERC_12,f%QBASE_2,f%OFLOW_1,g,f%QSURF+f%OFLOW_1+f%QBASE_2]
      a(1:6,1:2)=transpose(reshape([s%SATAREA,s%QSURF,s%EVAP_1,s%QPERC_12,s%QBASE_2,s%OFLOW_1],[2,6]))
      a(1:6,3:12)=transpose(reshape([p%SATAREA,p%QSURF,p%EVAP_1,p%QPERC_12,p%QBASE_2,p%OFLOW_1],[np,6]))
    end associate
    a(7:8,1:2)=jac
    a(9,1:2)=ds
    a(7:8,3:12)=par%dG_dPar
    a(9,3:12)=par%dRunoff_dPar
    ! Three structurally zero input rows are implicit in the sparse input interface.
    a(1:6,13:14)=0._wp
    a(2,13:14)=inputs%dQsurf
    a(3,13:14)=inputs%dEvap
    a(6,13:14)=inputs%dOflow
    a(7:8,13:14)=inputs%dG
    a(9,13:14)=inputs%dRunoff
  end subroutine production

  ! Freeze branch choices at the real point. At dry storage use the limiting
  ! TOPMODEL area and at overflow endpoints use the common first derivative.
  pure function model(x,option,rate) result(y)
    complex(wp), intent(in) :: x(nx)
    integer, intent(in) :: option,rate
    complex(wp) :: y(ny),u,w,t,phi,sigma,meanPower,crit,q0,weight
    real(wp), parameter :: eps=4.e-6_wp
    u=x(1)/x(3)
    w=x(2)/x(4)
    t=1-u/x(5)
    phi=1-(t+sqrt(t*t+eps))/(1+sqrt(1+eps))
    sigma=2*(x(8)-3)/sqrt(acos(-1._wp))
    if(option==3.or.rate==2) meanPower=moment(sigma,x(9))
    select case(option)
    case(1)
      y(1)=1-power(1-u,x(6))
    case(2)
      y(1)=x(7)*phi
    case(3)
      y(1)=0
      if(real(w,wp)>0)then
        crit=(x(9)*log(meanPower/w)-3)/sigma
        y(1)=1
        if(real(crit,wp)>0) y(1)=exp(-crit*crit)
      endif
    end select
    y(2)=x(13)*y(1)
    y(3)=x(14)*phi
    y(4)=x(11)*power(u,x(12))
    q0=x(10)
    if(rate==2) q0=q0*x(4)/(1000*x(9)*exp(x(9)*log(meanPower)))
    y(5)=q0*power(w,x(9))
    weight=0
    if(option/=1)then
      t=20*u-19
      if(real(t,wp)>=1)then
        weight=1
      else if(real(t,wp)>0)then
        weight=t**3*(10-15*t+6*t**2)
      endif
    endif
    y(6)=x(13)*(1-y(1))*weight
    y(7)=x(13)*(1-y(1))*(1-weight)-y(3)-y(4)
    y(8)=y(4)-y(5)
    y(9)=x(13)*(y(1)+(1-y(1))*weight)+y(5)
  end function model

  pure function power(x,a) result(p)
    complex(wp), intent(in) :: x,a
    complex(wp) :: p,s
    real(wp), parameter :: tau=1.e-6_wp/log(2._wp)
    ! Above 40 scales the correction is below working precision, including at x=1.
    s=x
    if(real(x,wp)<40*tau) s=tau*log(1+exp(x/tau))
    p=x*exp((a-1)*log(s))
  end function power

  ! Integrate 2 t exp(-t^2) exp((3+sigma*t)/n) over standardized Weibull
  ! coordinates using eight-point Gauss-Legendre on 24 half-unit panels.
  ! For these parameter sets sigma/n < 1.2 and the tail beyond 12 is negligible.
  pure function moment(sigma,n) result(value)
    complex(wp), intent(in) :: sigma,n
    complex(wp) :: value
    real(wp), parameter :: node(*)=[.1834346424956498_wp,.5255324099163290_wp, &
                                      .7966664774136267_wp,.9602898564975362_wp]
    real(wp), parameter :: wt(*)=[.3626837833783620_wp,.3137066458778873_wp, &
                                    .2223810344533745_wp,.1012285362903763_wp]
    real(wp) :: t
    integer :: panel,d,signum
    value=0
    do panel=0,23
      do d=1,4
        do signum=-1,1,2
          t=(2*panel+1+signum*node(d))/4
          value=value+wt(d)*t*exp((3+sigma*t)/n-t*t)/2
        enddo
      enddo
    enddo
  end function moment
end program soil_jacobian_unit
