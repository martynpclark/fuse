! Serial adapter for the differentiable two-store structure.
! SMODL and CSTATE stay fixed during a solve. Storage scales belong to each cell.
module cvodes_soil_module
  use iso_c_binding
  use ieee_arithmetic, only: ieee_is_finite
  use fsundials_core_mod, only: N_Vector, FN_VGetArrayPointer, SUNMatrix
  use fsunmatrix_dense_mod, only: FSUNDenseMatrix_Data
  use nrtype, only: wp
  use work_types, only: fuse_work
  use cvodes_solver_module, only: integrate_cvodes, cvodes_work
  use info_types, only: differentiable_solver_config
  use model_defn, only: nstate,cstate
  use model_defnames, only: iopt_watr_1,iopt_watr_2
  use soil_evaluate_module, only: evaluate_soil
  use soil_integration_module, only: begin_soil_trial, reset_soil_trial, soil_result, soil_converged
  use overshoot_module, only: get_bounds
  use xtry_2_str_module, only: XTRY_2_STR
  implicit none
  private
  public :: solve_cvodes_trial, solve_sequence, callback_counts, retry_trial
  type callback_counts
    integer :: rhs=0, quad=0, retry=0, jac=0, quadErrors=0
  end type
  type interval_data
    type(fuse_work) :: base, trial
    type(callback_counts) :: calls
  end type
contains
  ! Keep finite-difference probes at capacity possible, but avoid feeding
  ! large negative deficits to smooth_power (exp overflow). Endpoints use
  ! strict get_bounds checks, without this probe allowance.
  logical function retry_trial(cell,x)
    type(fuse_work), intent(in) :: cell
    real(wp), intent(in) :: x(2)
    real(wp) :: lo(2),hi(2)
    call get_bounds(cell,lo,hi)
    hi(1)=hi(1)*(1._wp+4._wp*sqrt(epsilon(1._wp)))
    retry_trial=any(x<lo).or.any(x>hi)
  end function

  integer(c_int) function soil_rhs(t,y,ydot,data) bind(C) result(rc)
    real(c_double), value :: t
    type(N_Vector) :: y,ydot
    type(c_ptr), value :: data
    rc=rate(y,ydot,data,.false.)
  end function

  integer(c_int) function soil_quad(t,y,qdot,data) bind(C) result(rc)
    real(c_double), value :: t
    type(N_Vector) :: y,qdot
    type(c_ptr), value :: data
    rc=rate(y,qdot,data,.true.)
  end function

  integer(c_int) function rate(y,out,data,quad) result(rc)
    type(N_Vector) :: y,out
    type(c_ptr), value :: data
    logical, intent(in) :: quad
    type(interval_data), pointer :: d
    real(c_double), pointer :: x(:),v(:)
    real(wp) :: g(2)
    call c_f_pointer(data,d)
    x=>FN_VGetArrayPointer(y)
    v=>FN_VGetArrayPointer(out)
    if (quad) then
      d%calls%quad=d%calls%quad+1
    else
      d%calls%rhs=d%calls%rhs+1
    endif
    rc=-1
    if (d%base%step%flux%eff_ppt<0._wp.or..not.all(ieee_is_finite(x))) return
    ! Reject negative trial states recoverably. Do not clip the solution.
    ! Allow positive numerical Jacobian probes just above upper capacity.
    if (retry_trial(d%base,x)) then
      d%calls%retry=d%calls%retry+1
      rc=1
      return
    endif
    call reset_soil_trial(d%base,d%trial)
    call evaluate_soil(d%trial,x,g)
    if (.not.all(ieee_is_finite(g))) return
    if (quad) then
      associate(f=>d%trial%step%flux)
        v=[f%eff_ppt,f%qsurf,f%evap_1,f%evap_2,f%qperc_12,f%qintf_1,f%qbase_2,f%oflow_1,f%oflow_2]
      end associate
    else
      v=g
    endif
    if (all(ieee_is_finite(v))) rc=0
  end function

  subroutine solve_cvodes_trial(cell,solver,dt,result)
    type(fuse_work), intent(in) :: cell
    type(differentiable_solver_config), intent(in) :: solver
    real(wp), intent(in) :: dt
    type(soil_result), intent(out) :: result
    type(soil_result) :: interval(1)
    type(callback_counts) :: calls(1)
    integer(c_int) :: flag
    character(200) :: msg
    result%message='CVODES requires ordered WATR_1, WATR_2'
    if (nstate/=2) return
    if (cell%step%flux%eff_ppt<0._wp) then
      result%message='CVODES: negative effective precipitation'
      return
    endif
    if (cstate(1)%isname/=iopt_watr_1.or.cstate(2)%isname/=iopt_watr_2) return
    call solve_sequence(cell,cell%num%x0,[0._wp,dt],[cell%step%flux%eff_ppt],[cell%step%force%pet], &
      solver%cvodes_rtol,interval,calls,flag,msg,solver%cvodes_atol,solver%cvodes_qatol, &
      qrtol=solver%cvodes_qrtol,nonlinCoef=solver%cvodes_nonlin_coef)
    if (flag/=0) then
      result%message='CVODES: '//trim(msg)
      result%stats%rhs_calls=calls(1)%rhs
      result%stats%max_iterations=-1
      return
    endif
    result=interval(1)
  end subroutine

  subroutine solve_sequence(cell,x0,edge,rain,pet,tol,result,calls,flag,msg,atol,qatol,analytical,qrtol,nonlinCoef)
    logical, optional, intent(in) :: analytical
    type(fuse_work), intent(in) :: cell
    real(wp), intent(in) :: x0(2),edge(:),rain(:),pet(:),tol
    type(soil_result), intent(out) :: result(:)
    type(callback_counts), intent(out) :: calls(:)
    integer(c_int), intent(out) :: flag
    character(*), intent(out) :: msg
    real(wp), optional, intent(in) :: atol,qatol,qrtol,nonlinCoef
    real(wp) :: state_tol,quad_tol
    type(cvodes_work) :: stats(size(rain))
    type(interval_data), allocatable, target :: ctx(:)
    type(c_ptr) :: handles(size(rain))
    type(c_funptr) :: jacFn
    real(wp) :: x(2,size(rain)),a(9,size(rain)),lo(2),hi(2),start(2),g(2),dt
    integer :: i,n

    n=size(rain)
    flag=-1
    msg='Invalid soil sequence'
    if (n<1.or.size(pet)/=n.or.size(edge)/=n+1.or.size(result)/=n.or.size(calls)/=n) return
    if (.not.all(ieee_is_finite(x0)).or..not.all(ieee_is_finite(rain)).or..not.all(ieee_is_finite(pet))) return
    call get_bounds(cell,lo,hi)
    if (any(x0<lo).or.any(x0>hi)) return
    allocate(ctx(n))
    do i=1,n
      call begin_soil_trial(cell,ctx(i)%base)
      ctx(i)%base%step%flux%eff_ppt=rain(i)
      ctx(i)%base%step%force%pet=pet(i)
      call begin_soil_trial(ctx(i)%base,ctx(i)%trial)
      ! Fortran 2008 opaque scalar TARGET. Only Fortran dereferences this
      ! address, as the identical type. No allocation moves until return.
      handles(i)=c_loc(ctx(i))
    enddo
    state_tol=tol*.01_wp
    quad_tol=state_tol
    if (present(atol)) state_tol=atol
    if (present(qatol)) quad_tol=qatol
    jacFn=c_null_funptr
    if (present(analytical)) then
      if (analytical) jacFn=c_funloc(soilJac)
    endif
    call integrate_cvodes(soil_rhs,soil_quad,handles,edge,x0,tol,state_tol,quad_tol,x,a,flag,msg,stats,jacFn, &
                           qrtol,nonlinCoef)
    calls=ctx%calls
    if (flag/=0) return
    do i=1,n
      if (any(x(:,i)<lo).or.any(x(:,i)>hi)) then
        flag=-1
        write(msg,'(a,i0)') 'Inadmissible soil endpoint at interval ',i
        return
      endif
    enddo

    ! Publish only after every interval succeeds. No derivative payload.
    start=x0
    do i=1,n
      dt=edge(i+1)-edge(i)
      associate(r=>result(i),w=>ctx(i)%trial)
        call reset_soil_trial(ctx(i)%base,w)
        call evaluate_soil(w,x(:,i),g)
        call XTRY_2_STR(start,r%state0,w%par%param_derive)
        r%state1=w%step%state1
        r%dx_dt=w%step%dx_dt  ! endpoint tendencies
        r%flux=w%step%flux    ! retain endpoint SATAREA (fraction)
        r%dt=dt
        r%stats%rhs_calls=calls(i)%rhs
        r%stats%jac_calls=int(stats(i)%jac)
        r%stats%accepted=int(stats(i)%steps)
        r%stats%rejected=int(stats(i)%errors+stats(i)%quad_errors)
        r%stats%nonconverged=int(stats(i)%nonlinear_failures)
        calls(i)%quadErrors=int(stats(i)%quad_errors)
        r%stats%iterations=int(stats(i)%iterations)
        r%stats%max_iterations=-1
        r%flux%soil_steps=r%stats%accepted
        r%flux%soil_rhs=r%stats%rhs_calls
        r%flux%soil_jac=r%stats%jac_calls
        r%flux%soil_errors=r%stats%rejected
        r%flux%soil_failures=r%stats%nonconverged
        associate(b=>r%amount,f=>r%flux)
          b%eff_ppt=a(1,i)
          b%qsurf=a(2,i)
          b%evap_1=a(3,i)
          b%evap_2=a(4,i)
          b%qperc_12=a(5,i)
          b%qintf_1=a(6,i)
          b%qbase_2=a(7,i)
          b%oflow_1=a(8,i)
          b%oflow_2=a(9,i)
          f%eff_ppt=b%eff_ppt/dt
          f%qsurf=b%qsurf/dt
          f%evap_1=b%evap_1/dt
          f%evap_2=b%evap_2/dt
          f%qperc_12=b%qperc_12/dt
          f%qintf_1=b%qintf_1/dt
          f%qbase_2=b%qbase_2/dt
          f%oflow_1=b%oflow_1/dt
          f%oflow_2=b%oflow_2/dt
        end associate
        r%status=soil_converged
      end associate
      start=x(:,i)
    enddo
  end subroutine

  ! CVODES requests df/dS, before scaling by the BDF coefficient.
  integer(c_int) function soilJac(t,y,fy,matrix,data,tmp1,tmp2,tmp3) bind(C) result(rc)
    real(c_double), value :: t
    type(N_Vector) :: y,fy,tmp1,tmp2,tmp3
    type(SUNMatrix) :: matrix
    type(c_ptr), value :: data
    type(interval_data), pointer :: d
    real(c_double), pointer :: x(:),jac(:,:)
    real(wp) :: g(2)
    call c_f_pointer(data,d)
    x=>FN_VGetArrayPointer(y)
    rc=-1
    if (.not.all(ieee_is_finite(x))) return
    if (retry_trial(d%base,x)) then
      rc=1
      return
    endif
    jac(1:2,1:2)=>FSUNDenseMatrix_Data(matrix)
    call reset_soil_trial(d%base,d%trial)
    d%calls%jac=d%calls%jac+1
    call evaluate_soil(d%trial,x,g,jac)
    if (all(ieee_is_finite(jac))) rc=0
  end function soilJac
end module
