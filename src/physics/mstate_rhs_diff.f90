module MSTATE_RHS_DIFF_module

  use fuse_globaldata, only: isDebug   ! print flag

  implicit none

  private
  public :: MSTATE_RHS_DIFF

contains

  SUBROUTINE MSTATE_RHS_DIFF(fuseStruct, g_x, J_g, par, inputs)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes time derivatives of all states for all model combinations
  ! ---------------------------------------------------------------------------------------
  use soil_partials_module, only: soilParPartials, soilInputPartials, iEffPpt
  USE nrtype                              ! variable types, etc.
  USE work_types, only: fuse_work         ! fuse work data type
  USE model_defn                          ! model definition structure
  USE model_defnames                      ! model names
  use str_2_xtry_module                   ! puts FUSE state structure into state vector
  ! input-output
  type(fuse_work), intent(inout)            :: fuseStruct  ! fuse work structure
  ! output
  real(wp)       , intent(out)              :: g_x(:)      ! dx/dt=g(x)
  real(wp)       , intent(out)  , optional  :: J_g(:,:)    ! flux Jacobian matrix
  type(soilParPartials), optional, intent(inout) :: par
  type(soilInputPartials), optional, intent(inout) :: inputs
  ! internal
  integer(i4b)                             :: iState
  logical(lgt)                              :: comp_dflux  ! flag to compute flux derivatives
  ! -------------------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   M_FLUX => fuseStruct%step%flux         , &  ! fluxes
   DX_DT  => fuseStruct%step%dx_dt        , &  ! time derivative in states
   df_dS  => fuseStruct%adj%df_dS         , &  ! derivative in fluxes w.r.t. states
   MPARAM => fuseStruct%par%param_adjust    &  ! adjustable model parameters
   ) ! (associate)
  ! -------------------------------------------------------------------------------------------------

  ! check if Jacobian is desired
  comp_dflux = present(J_g)

  ! ---------------------------------------------------------------------------------------
  ! (1) UPPER LAYER
  ! ---------------------------------------------------------------------------------------

  ! compute time derivatives
  SELECT CASE(SMODL%iARCH1)
   CASE(iopt_tension2_1) ! tension storage sub-divided into recharge and excess
    DX_DT%TENS_1A = M_FLUX%EFF_PPT - M_FLUX%QSURF - M_FLUX%EVAP_1A - M_FLUX%RCHR2EXCS
    DX_DT%TENS_1B = M_FLUX%RCHR2EXCS - M_FLUX%EVAP_1B - M_FLUX%TENS2FREE_1
    DX_DT%FREE_1  = M_FLUX%TENS2FREE_1 - M_FLUX%QPERC_12 - M_FLUX%QINTF_1 - M_FLUX%OFLOW_1
   CASE(iopt_tension1_1) ! upper layer broken up into tension and free storage
    DX_DT%TENS_1  = M_FLUX%EFF_PPT - M_FLUX%QSURF - M_FLUX%EVAP_1 - M_FLUX%TENS2FREE_1
    DX_DT%FREE_1  = M_FLUX%TENS2FREE_1 - M_FLUX%QPERC_12 - M_FLUX%QINTF_1 - M_FLUX%OFLOW_1
   CASE(iopt_onestate_1) ! upper layer defined by a single state variable
    DX_DT%WATR_1  = M_FLUX%EFF_PPT - M_FLUX%QSURF - M_FLUX%EVAP_1 - M_FLUX%QPERC_12 - M_FLUX%QINTF_1 &
                    - M_FLUX%OFLOW_1
   CASE DEFAULT
    print *, "SMODL%iARCH1 must be iopt_tension2_1, iopt_tension1_1, or iopt_onestate_1"
    STOP
  END SELECT  ! (upper layer architecture)

  ! ---------------------------------------------------------------------------------------
  ! (2) LOWER LAYER
  ! ---------------------------------------------------------------------------------------

  ! compute time derivatives
  SELECT CASE(SMODL%iARCH2)
   CASE(iopt_tens2pll_2) ! tension reservoir plus two parallel tanks
    DX_DT%TENS_2  = M_FLUX%QPERC_12*(1._WP-MPARAM%PERCFRAC) - M_FLUX%EVAP_2 - M_FLUX%TENS2FREE_2
    DX_DT%FREE_2A = M_FLUX%QPERC_12*(MPARAM%PERCFRAC/2._WP) + M_FLUX%TENS2FREE_2/2._WP - M_FLUX%QBASE_2A &
                    - M_FLUX%OFLOW_2A
    DX_DT%FREE_2B = M_FLUX%QPERC_12*(MPARAM%PERCFRAC/2._WP) + M_FLUX%TENS2FREE_2/2._WP - M_FLUX%QBASE_2B &
                    - M_FLUX%OFLOW_2B
   CASE(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2,iopt_fixedsiz_2) ! single state
    ! (NOTE: M_FLUX%OFLOW_2=0 for 'unlimfrc_2','unlimpow_2','topmdexp_2') 
    DX_DT%WATR_2  = M_FLUX%QPERC_12 - M_FLUX%EVAP_2 - M_FLUX%QBASE_2 - M_FLUX%OFLOW_2
   CASE DEFAULT
    print *, "SMODL%iARCH2 must be iopt_tens2pll_2, iopt_unlimfrc_2, iopt_unlimpow_2"
    print *, "  iopt_topmdexp_2, or iopt_fixedsiz_2"
    STOP
  END SELECT

  ! Assemble the two-store Jacobian in the same state order as STR_2_XTRY.
  ! Assume no interflow, lower-layer evaporation or lower-layer overflow.
  if(comp_dflux)then
    if(SMODL%iARCH1 /= iopt_onestate_1) stop "mstate_rhs: only iopt_onestate_1 currently implemented"
    if(SMODL%iARCH2 == iopt_tens2pll_2) stop "mstate_rhs: iopt_tens2pll_2 not currently implemented"
    do iState=1,nState
      select case(cState(iState)%iSNAME)
        case(iopt_WATR_1)
          J_g(iState,:) = -df_dS%QSURF - df_dS%EVAP_1 - df_dS%QPERC_12 - df_dS%OFLOW_1
        case(iopt_WATR_2)
          J_g(iState,:) = df_dS%QPERC_12 - df_dS%QBASE_2
        case default
          stop "mstate_rhs: unsupported state in two-store Jacobian"
      end select
    enddo
  endif

  ! ---------------------------------------------------------------------------------------

  ! ---------------------------------------------------------------------------------------
  ! Assemble the same signed balances for soil parameters and independent inputs.
  ! Combine QSURF and OFLOW_1 before subtracting evaporation and percolation.
  if(present(par))then
    associate(df=>fuseStruct%adj%df_dPar)
      par%dRunoff_dPar = (df%QSURF + df%OFLOW_1) + df%QBASE_2
      do iState=1,nState
        select case(cState(iState)%iSNAME)
          case(iopt_WATR_1)
            par%dG_dPar(iState,:) = -(df%QSURF + df%OFLOW_1) - df%EVAP_1 - df%QPERC_12
          case(iopt_WATR_2)
            par%dG_dPar(iState,:) = df%QPERC_12 - df%QBASE_2
          case default
            error stop 'mstate_rhs: unexpected parameter Jacobian row'
        end select
      enddo
    end associate
  endif
  if(present(inputs))then
    allocate(inputs%dG(nState,size(inputs%dRunoff)))
    inputs%dRunoff=inputs%dQsurf+inputs%dOflow
    do iState=1,nState
      select case(cState(iState)%iSNAME)
        case(iopt_WATR_1)
          inputs%dG(iState,:)=-inputs%dEvap
          inputs%dG(iState,iEffPpt)=1._wp-inputs%dRunoff(iEffPpt)
        case(iopt_WATR_2)
          inputs%dG(iState,:)=0._wp
        case default
          error stop 'mstate_rhs: unexpected input Jacobian row'
      end select
    enddo
  endif

  ! (3) FINALIZE
  ! ---------------------------------------------------------------------------------------

  ! extract dx_dt from fuse structure
  call STR_2_XTRY(dx_dt, g_x) 
  ! ---------------------------------------------------------------------------------------

  end associate  ! end association with variables in the data structures
  END SUBROUTINE MSTATE_RHS_DIFF

end module MSTATE_RHS_DIFF_module
