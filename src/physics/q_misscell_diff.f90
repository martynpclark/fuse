module Q_MISSCELL_DIFF_module
  
  implicit none

  private
  public :: Q_MISSCELL_DIFF

contains

  SUBROUTINE Q_MISSCELL_DIFF(fuseStruct, want_dflux, parIndex, inputs)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007 
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes miscellaneous fluxes:
  !   RCHR2EXCS   = flow from recharge to excess (mm day-1)
  !   TENS2FREE_1 = flow from tension storage to free storage in the upper layer (mm day-1)
  !   TENS2FREE_2 = flow from tension storage to free storage in the lower layer (mm day-1)
  !   OFLOW_1     = overflow from the upper soil layer (mm day-1)
  !   OFLOW_2     = overflow from the lower soil layer (mm day-1)
  ! ---------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE work_types, only: fuse_work                       ! fuse work type
  USE model_defn                                        ! model definition structure
  USE model_defnames
  use par_derive_module, only: nParSoil, iMaxWatr1
  use soil_partials_module, only: soilInputPartials, iEffPpt
  USE smoothers, only: smoother, smoothstep5_w, smoothstep5_dwds
  IMPLICIT NONE
  ! input-output
  type(fuse_work), intent(inout)         :: fuseStruct  ! fuse work structure
  logical(lgt), intent(in), optional     :: want_dflux  ! if we want flux derivatives
  integer(i4b), intent(in), optional :: parIndex(nParSoil)
  type(soilInputPartials), intent(inout), optional :: inputs
  ! internal
  logical(lgt)                           :: comp_dflux  ! flag to compute flux derivatives
  REAL(WP), PARAMETER                    :: PSMOOTH=0.05_WP ! smoothing parameter
  integer(i4b)                           :: iState
  real(wp)                               :: delta, dW_dS
  REAL(WP)                               :: W_FUNC      ! result from smoother
  ! -------------------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   M_FLUX => fuseStruct%step%flux         , &  ! fluxes
   TSTATE => fuseStruct%step%state1       , &  ! trial state variables (end of step)
   MPARAM => fuseStruct%par%param_adjust  , &  ! adjustable model parameters
   DPARAM => fuseStruct%par%param_derive    &  ! derived model parameters
   ) ! (associate)
  ! ---------------------------------------------------------------------------------------
 
  ! check the need to compute flux derivatives
  comp_dflux = .false.; if(present(want_dflux)) comp_dflux = want_dflux

  ! ---------------------------------------------------------------------------------------
  SELECT CASE(SMODL%iARCH1)
   CASE(iopt_tension2_1) ! tension storage sub-divided into recharge and excess
    ! compute flow from recharge to excess (mm s-1)
    W_FUNC = SMOOTHER(TSTATE%TENS_1A,DPARAM%MAXTENS_1A,PSMOOTH)
    M_FLUX%RCHR2EXCS   = W_FUNC * (M_FLUX%EFF_PPT - M_FLUX%QSURF)
    ! compute flow from tension storage to free storage (mm s-1)
    W_FUNC = SMOOTHER(TSTATE%TENS_1B,DPARAM%MAXTENS_1B,PSMOOTH)
    M_FLUX%TENS2FREE_1 = W_FUNC * M_FLUX%RCHR2EXCS
    ! compute over-flow of free water
    W_FUNC = SMOOTHER(TSTATE%FREE_1,DPARAM%MAXFREE_1,PSMOOTH)
    M_FLUX%OFLOW_1     = W_FUNC * M_FLUX%TENS2FREE_1
   CASE(iopt_tension1_1) ! upper layer broken up into tension and free storage
    ! no separate recharge zone (flux should never be used)
    M_FLUX%RCHR2EXCS   = 0._WP
    ! compute flow from tension storage to free storage (mm s-1)
    W_FUNC = SMOOTHER(TSTATE%TENS_1,DPARAM%MAXTENS_1,PSMOOTH)
    M_FLUX%TENS2FREE_1 = W_FUNC * (M_FLUX%EFF_PPT - M_FLUX%QSURF)
    ! compute over-flow of free water
    W_FUNC = SMOOTHER(TSTATE%FREE_1,DPARAM%MAXFREE_1,PSMOOTH)
    M_FLUX%OFLOW_1     = W_FUNC * M_FLUX%TENS2FREE_1
   CASE(iopt_onestate_1) ! upper layer defined by a single state variable
    ! no tension stores
    M_FLUX%RCHR2EXCS   = 0._WP
    M_FLUX%TENS2FREE_1 = 0._WP
    ! VIC already directs all precipitation to surface runoff at capacity.
    M_FLUX%OFLOW_1 = 0._wp
    if(comp_dflux) fuseStruct%adj%df_dS(:)%OFLOW_1 = 0._wp
    if(present(parIndex))then
      ! Clear the inactive transfers as well as the VIC overflow row.
      associate(df=>fuseStruct%adj%df_dPar)
        df%RCHR2EXCS=0._wp
        df%TENS2FREE_1=0._wp
        df%TENS2FREE_2=0._wp
        df%OFLOW_1=0._wp
        df%OFLOW_2=0._wp
        df%OFLOW_2A=0._wp
        df%OFLOW_2B=0._wp
      end associate
    endif
    if(SMODL%iQSURF /= iopt_arno_x_vic)then
      delta = PSMOOTH*MPARAM%MAXWATR_1
      W_FUNC = smoothstep5_w(TSTATE%WATR_1,MPARAM%MAXWATR_1,delta)
      M_FLUX%OFLOW_1 = W_FUNC * (M_FLUX%EFF_PPT - M_FLUX%QSURF)
      if(present(inputs)) inputs%dOflow(iEffPpt)=W_FUNC*(1._wp-M_FLUX%SATAREA)
      if(comp_dflux.or.present(parIndex)) dW_dS = smoothstep5_dwds(TSTATE%WATR_1,MPARAM%MAXWATR_1,delta)
      if(present(parIndex))then
        ! At fixed WATR_1 both the onset and width move with MAXWATR_1.
        ! The inflow term includes all QSURF columns, including groundwater parameters.
        associate(df=>fuseStruct%adj%df_dPar, ic=>parIndex(iMaxWatr1))
          df%OFLOW_1 = -W_FUNC*df%QSURF
          df(ic)%OFLOW_1 = df(ic)%OFLOW_1 - (TSTATE%WATR_1/MPARAM%MAXWATR_1)*dW_dS * &
                            (M_FLUX%EFF_PPT-M_FLUX%QSURF)
        end associate
      endif
      if(comp_dflux)then
        ! QSURF can depend on either layer. Only WATR_1 controls the overflow fraction.
        associate(df_dS => fuseStruct%adj%df_dS)
          df_dS(:)%OFLOW_1 = -W_FUNC * df_dS(:)%QSURF
          do iState=1,nState
            if(cState(iState)%iSNAME==iopt_WATR_1)then
              df_dS(iState)%OFLOW_1 = df_dS(iState)%OFLOW_1 + dW_dS * (M_FLUX%EFF_PPT - M_FLUX%QSURF)
            endif
          enddo
        end associate
      endif
    endif
   CASE DEFAULT
    print *, "SMODL%iARCH1 must be iopt_tension2_1, iopt_tension1_1, or iopt_onestate_1"
    STOP
  END SELECT

  ! ---------------------------------------------------------------------------------------
  SELECT CASE(SMODL%iARCH2)
   CASE(iopt_tens2pll_2) ! tension reservoir plus two parallel tanks
    ! compute flow from tension storage to free storage (mm s-1)
    W_FUNC = SMOOTHER(TSTATE%TENS_2,DPARAM%MAXTENS_2,PSMOOTH)
    M_FLUX%TENS2FREE_2 = W_FUNC * M_FLUX%QPERC_12*(1._WP-MPARAM%PERCFRAC)
    ! compute over-flow of free water in the primary reservoir
    W_FUNC = SMOOTHER(TSTATE%FREE_2A,DPARAM%MAXFREE_2A,PSMOOTH)
    M_FLUX%OFLOW_2A    = W_FUNC * (M_FLUX%QPERC_12*(MPARAM%PERCFRAC/2._WP) + M_FLUX%TENS2FREE_2/2._WP)
    ! compute over-flow of free water in the secondary reservoir
    W_FUNC = SMOOTHER(TSTATE%FREE_2B,DPARAM%MAXFREE_2B,PSMOOTH)
    M_FLUX%OFLOW_2B    = W_FUNC * (M_FLUX%QPERC_12*(MPARAM%PERCFRAC/2._WP) + M_FLUX%TENS2FREE_2/2._WP)
    ! compute total overflow
    M_FLUX%OFLOW_2     = M_FLUX%OFLOW_2A + M_FLUX%OFLOW_2B
   CASE(iopt_fixedsiz_2)
    ! no tension store
    M_FLUX%TENS2FREE_2 = 0._WP
    M_FLUX%OFLOW_2A    = 0._WP
    M_FLUX%OFLOW_2B    = 0._WP
    ! compute over-flow of free water
    W_FUNC = SMOOTHER(TSTATE%WATR_2,MPARAM%MAXWATR_2,PSMOOTH)
    M_FLUX%OFLOW_2     = W_FUNC * M_FLUX%QPERC_12
   CASE(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2) ! unlimited size
    M_FLUX%TENS2FREE_2 = 0._WP
    M_FLUX%OFLOW_2     = 0._WP
    M_FLUX%OFLOW_2A    = 0._WP
    M_FLUX%OFLOW_2B    = 0._WP
   CASE DEFAULT
    print *, "SMODL%iARCH2 must be iopt_tens2pll_2, iopt_unlimfrc_2, iopt_unlimpow_2"
    print *, "  iopt_topmdexp_2, or iopt_fixedsiz_2"
    STOP
  END SELECT
  
  end associate  ! end association with variables in the data structures
  END SUBROUTINE Q_MISSCELL_DIFF

end module Q_MISSCELL_DIFF_module
