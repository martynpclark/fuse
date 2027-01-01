! Double precision soil benchmark. The R driver writes one daily forcing series per run.
program soil_precision
  use iso_c_binding, only: c_int
  use iso_fortran_env, only: int64
  use nrtype, only: wp
  use model_defn, only: SMODL
  use model_defnames
  use multiparam, only: MPARAM
  use work_types, only: fuse_work
  use multi_flux_types, only: FLUXES
  use info_types, only: differentiable_solver_config
  use assign_stt_module, only: assign_stt
  use par_derive_module, only: par_derive
  use soil_integration_module, only: soil_result, soil_converged
  use implicit_solve_module, only: solve_refined_trial
  use cvodes_soil_module, only: solve_sequence, callback_counts
  implicit none
  integer, parameter :: runoff(*)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  type(FLUXES), parameter :: zero_flux=FLUXES( &
    EVAP_0=0._wp,PIN0=0._wp,PTHRU=0._wp,EFF_PPT=0._wp, &
    SATAREA=0._wp,QSURF=0._wp,EVAP_1A=0._wp,EVAP_1B=0._wp, &
    EVAP_1=0._wp,EVAP_2=0._wp,RCHR2EXCS=0._wp,TENS2FREE_1=0._wp, &
    TENS2FREE_2=0._wp,QINTF_1=0._wp,QPERC_12=0._wp,QBASE_2=0._wp, &
    QBASE_2A=0._wp,QBASE_2B=0._wp,OFLOW_1=0._wp,OFLOW_2=0._wp, &
    OFLOW_2A=0._wp,OFLOW_2B=0._wp,ERR_WATR_1=0._wp,ERR_TENS_1=0._wp, &
    ERR_FREE_1=0._wp,ERR_TENS_1A=0._wp,ERR_TENS_1B=0._wp,ERR_WATR_2=0._wp, &
    ERR_TENS_2=0._wp,ERR_FREE_2=0._wp,ERR_FREE_2A=0._wp,ERR_FREE_2B=0._wp, &
    CHK_TIME=0._wp)
  type(fuse_work) :: work
  type(differentiable_solver_config) :: solver
  type(soil_result), allocatable :: result(:)
  type(callback_counts), allocatable :: calls(:)
  real(wp), allocatable :: rain(:),pet(:),edge(:)
  real(wp) :: initial(2),rtol,atol,qrtol,qatol,nonlinCoef,startDay
  integer :: id,n,i,option,reps,ierr,failedDay,daily,timing,failures
  integer(int64) :: rate
  character(8) :: method
  character(256) :: message
  logical :: analytical,reuse
  character(32) :: mode

  call get_command_argument(1,mode)
  if(mode/=''.and.mode/='--tolerances')error stop 'unknown benchmark mode'

  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  SMODL%iQBSAT=iopt_direct_qbs
  call assign_stt()
  allocate(work%adj%df_dS(2))
  work%adj%df_dS=zero_flux
  work%step%flux=zero_flux
  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRACTEN=.5_wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%TISHAPE=2._wp

  call system_clock(count_rate=rate)
  open(newunit=daily,file='daily.csv',status='replace')
  open(newunit=timing,file='timing.csv',status='replace')
  open(newunit=failures,file='solver_failures.csv',status='replace')
  write(daily,'(a)') 'id,day,s1,s2,area,qs,of,perc,evap,base,runoff,steps,rhs,quad,jac,analytic,retry,'// &
                     'newton,errors,quad_errors,nonlinear_failures,physics'
  write(timing,'(a)') 'id,rep,batch,seconds'
  write(failures,'(a)') 'id,day,message'
  do
    read(*,*,iostat=ierr) id,n,option,method,reps,solver%euler_substeps,solver%err_iter_func,rtol,atol, &
      initial,MPARAM%AXV_BEXP,MPARAM%SAREAMAX,MPARAM%LOGLAMB,MPARAM%PERCRTE,MPARAM%PERCEXP,MPARAM%BASERTE,MPARAM%QB_POWR
    if(is_iostat_end(ierr))exit
    if(ierr/=0.or.rate<=0)error stop 'precision input or clock error'
    ! Preserve the original precision plan format and CVODES defaults.
    qrtol=rtol
    qatol=atol
    nonlinCoef=.1_wp
    startDay=0
    if(mode=='--tolerances')read(*,*)qrtol,qatol,nonlinCoef,startDay
    SMODL%iQSURF=runoff(option)
    work%par%param_adjust=MPARAM
    call par_derive(work%par,'differentiable',ierr,message)
    if(ierr/=0)error stop trim(message)
    analytical=index(method,'A')>0
    reuse=index(method,'R')>0
    allocate(result(n),calls(n),rain(n),pet(n),edge(n+1))
    do i=1,n
      read(*,*)rain(i),pet(i)
    enddo
    edge=[(startDay+real(i,wp),i=0,n)]
    call benchmark()
    if(failedDay/=0)write(failures,'(i0,",",i0,",",a)')id,failedDay,'"'//trim(message)//'"'
    deallocate(result,calls,rain,pet,edge)
  enddo
  close(daily)
  close(timing)
  close(failures)

contains

  subroutine benchmark()
    integer(int64) :: start,finish
    integer :: k,batch,j
    real(wp) :: elapsed

    call simulate() ! warm up with identical forcing and initial state
    if(failedDay/=0)return
    batch=1
    do k=1,reps
      do
        call system_clock(start)
        do j=1,batch
          call simulate()
          if(failedDay/=0)return
        enddo
        call system_clock(finish)
        elapsed=real(finish-start,wp)/rate
        if(reps==1.or.k>1.or.elapsed>=.005_wp.or.batch>=4096)exit
        batch=batch*2
      enddo
      write(timing,'(3(i0,","),es24.16e3)')id,k,batch,elapsed/batch
    enddo
    do j=1,n
      associate(r=>result(j),a=>result(j)%amount,s=>result(j)%stats,c=>calls(j))
        ! Numerical Jacobian probes are already RHS calls. CVODES also evaluates
        ! the endpoint once to publish the saturated area and tendencies.
        write(daily,'(2(i0,","),9(es25.16e3,","),10(i0,","),i0)')id,j,r%state1%watr_1,r%state1%watr_2, &
          r%flux%satarea,a%qsurf,a%oflow_1,a%qperc_12,a%evap_1,a%qbase_2,a%qsurf+a%oflow_1+a%qbase_2, &
          s%accepted,s%rhs_calls,c%quad,s%jac_calls,merge(s%jac_calls,c%jac,method=='IE'),c%retry, &
          s%iterations,s%rejected-c%quadErrors,c%quadErrors,s%nonconverged, &
          s%rhs_calls+c%quad-c%retry+c%jac+merge(0,1,method=='IE')
      end associate
    enddo
  end subroutine benchmark

  subroutine simulate()
    integer :: j
    integer(c_int) :: flag
    real(wp) :: x(2)

    failedDay=0
    if(reuse)then
      call solve_sequence(work,initial,edge,rain,pet,rtol,result,calls,flag,message,atol,qatol,analytical,qrtol,nonlinCoef)
      if(flag/=0)then
        ! A sequence failure discards all endpoints. Locate the last callback.
        failedDay=max(1,findloc(calls%rhs>0,.true.,dim=1,back=.true.))
      endif
      return
    endif
    x=initial
    do j=1,n
      if(method=='IE')then
        work%step%flux%eff_ppt=rain(j)
        work%step%force%pet=pet(j)
        call solve_refined_trial(work,solver,1._wp,x,result(j))
        if(result(j)%status/=soil_converged)then
          message=result(j)%message
          failedDay=j
          return
        endif
      else
        ! Use identical absolute times in the allocation and reuse experiments.
        call solve_sequence(work,x,edge(j:j+1),rain(j:j),pet(j:j),rtol,result(j:j),calls(j:j), &
                            flag,message,atol,qatol,analytical,qrtol,nonlinCoef)
        if(flag/=0)then
          failedDay=j
          return
        endif
      endif
      x=[result(j)%state1%watr_1,result(j)%state1%watr_2]
    enddo
  end subroutine simulate
end program soil_precision
