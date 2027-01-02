module QSATEXCESS_DIFF_MODULE

  implicit none

  private
  public :: QSATEXCESS_DIFF

contains 

  SUBROUTINE QSATEXCESS_DIFF(fuseStruct, want_dflux, parIndex)
  ! -------------------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! -------------------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes the saturated area and surface runoff
  ! -------------------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE work_types, only: fuse_work                       ! fuse work type
  USE model_defn                                        ! model definition structure
  USE model_defnames
  use par_derive_module, only: nParSoil, iLogLamb, iQbPowr, iMaxWatr2
  use multiconst, only: pi
  use smoothers, only: smooth_power, power_eps, smooth_fraction, evap_eps
  IMPLICIT NONE
  ! input-output
  type(fuse_work), intent(inout)         :: fuseStruct  ! fuse work structure
  logical(lgt), intent(in), optional     :: want_dflux  ! if we want flux derivatives
  ! Supplying the validated soilParIndex map requests fixed-input TOPMODEL partials.
  integer(i4b), intent(in), optional :: parIndex(nParSoil)
  ! internal variables -- vic
  real(wp) :: u, unsaturated, d_unsat_du, ds_dw
  ! internal variables -- prms
  real(wp) :: phi, dphi_dz
  ! internal variables -- topmodel
  real(wp), parameter :: zeta0=3._wp
  real(wp) :: sigma, zetaCrit, z, dArea_dCrit, n, nOverPow
  ! derivatives
  logical(lgt)                           :: comp_dflux  ! flag to compute flux derivatives
  integer(i4b)                           :: iState      ! state index  
  real(wp) :: w, wmax, b
  
  ! -------------------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   TSTATE => fuseStruct%step%state1      , &  ! trial state variables (end of step)
   M_FLUX => fuseStruct%step%flux        , &  ! fluxes
   dfx_dS => fuseStruct%adj%df_dS        , &  ! deriv in fluxes w.r.t. states
   MPARAM => fuseStruct%par%param_adjust , &  ! adjustable model parameters
   DPARAM => fuseStruct%par%param_derive   &  ! derived model parameters
   ) ! (associate)
  ! -------------------------------------------------------------------------------------------------
 
  ! check the need to compute flux derivatives
  comp_dflux = .false.; if(present(want_dflux)) comp_dflux = want_dflux

  ! Clear the inactive state columns when reusing the derivative workspace.
  if(comp_dflux) dfx_dS(:)%SATAREA = 0._wp

  if(present(parIndex))then
    if(SMODL%iQSURF/=iopt_tmdl_param) error stop "QSATEXCESS_DIFF: parameter partials require TOPMODEL"
    if(.not.allocated(fuseStruct%adj%df_dPar)) error stop "QSATEXCESS_DIFF: missing parameter workspace"
    if(minval(parIndex([iLogLamb,iQbPowr,iMaxWatr2]))<1 .or. &
       maxval(parIndex)>size(fuseStruct%adj%df_dPar)) error stop "QSATEXCESS_DIFF: invalid soil map"
    fuseStruct%adj%df_dPar(:)%SATAREA = 0._wp
  endif

  ! saturated area method
  SELECT CASE(SMODL%iQSURF)
  
   ! ------------------------------------------------------------------------------------------------
   ! ----- ARNO/Xzang/VIC parameterization (upper zone control) -------------------------------------
   ! ------------------------------------------------------------------------------------------------
   CASE(iopt_arno_x_vic)
  
    ! define variables
    w    = TSTATE%WATR_1
    wmax = MPARAM%MAXWATR_1
    b    = MPARAM%AXV_BEXP

    ! ----- compute flux ----------------------------------------------------------------------------
    u  = 1._wp - w/wmax
    call smooth_power(u, b, power_eps, unsaturated, d_unsat_du)
    M_FLUX%SATAREA = 1._wp - unsaturated

    if(comp_dflux)then
      ! The two minus signs from the area and normalized deficit cancel.
      ds_dw = d_unsat_du/wmax

      ! Each upper-layer store contributes one-for-one to WATR_1.
      do iState=1,nState
        select case(cState(iState)%iSNAME)
          case(iopt_WATR_1,iopt_TENS_1,iopt_TENS1A,iopt_TENS1B,iopt_FREE_1)
            dfx_dS(iState)%SATAREA = ds_dw
        end select
      enddo
    endif

   ! ------------------------------------------------------------------------------------------------
   ! ----- PRMS variant (fraction of upper tension storage) ----------------------------------------- 
   ! ------------------------------------------------------------------------------------------------
   CASE(iopt_prms_varnt)
    
    select case(SMODL%iARCH1)
    case(iopt_onestate_1)
      ! Smooth the diagnostic tension fraction once, before the cap on TENS_1.
      call smooth_fraction(TSTATE%WATR_1/DPARAM%MAXTENS_1, evap_eps, phi, dphi_dz)
      M_FLUX%SATAREA = MPARAM%SAREAMAX * phi

      if(comp_dflux)then
        do iState=1,nState
          if(cState(iState)%iSNAME==iopt_WATR_1)then
            dfx_dS(iState)%SATAREA = MPARAM%SAREAMAX * dphi_dz / DPARAM%MAXTENS_1
          endif
        enddo
      endif
    case(iopt_tension1_1,iopt_tension2_1)
      ! TENS_1 is a prognostic storage or the sum of the two tension stores.
      M_FLUX%SATAREA = MIN(TSTATE%TENS_1/DPARAM%MAXTENS_1, 1._wp) * MPARAM%SAREAMAX
      if(comp_dflux) stop "qsatexcess: PRMS derivatives require onestate_1"
    case default
      stop "qsatexcess: unknown upper-layer architecture"
    end select

   ! ------------------------------------------------------------------------------------------------
   ! ----- TOPMODEL (shifted Weibull distribution of the log topographic index) ---------------------
   ! ------------------------------------------------------------------------------------------------
   case(iopt_tmdl_param)

    w = TSTATE%WATR_2
    if(w<=0._wp)then
      ! The saturated fraction and its slope both vanish at zero storage.
      M_FLUX%SATAREA = 0._wp
    else
      sigma = 2._wp*(MPARAM%LOGLAMB-zeta0)/sqrt(pi)
      zetaCrit = MPARAM%QB_POWR*(log(DPARAM%POWLAMB) + log(MPARAM%MAXWATR_2) - log(w))
      z = max(0._wp,zetaCrit-zeta0)/sigma
      M_FLUX%SATAREA = exp(-z**2)

      if(present(parIndex))then
        ! At fixed WATR_2, LOGLAMB changes both the threshold and the Weibull
        ! scale. QB_POWR changes the threshold directly and through POWLAMB.
        n = MPARAM%QB_POWR
        nOverPow = n/DPARAM%POWLAMB
        dArea_dCrit = -2._wp*z*M_FLUX%SATAREA/sigma
        associate(df => fuseStruct%adj%df_dPar)
          df(parIndex(iLogLamb))%SATAREA = dArea_dCrit * &
              (nOverPow*fuseStruct%par%dPowLamb_dLogLamb - 2._wp*z/sqrt(pi))
          df(parIndex(iQbPowr))%SATAREA = dArea_dCrit * &
              (zetaCrit/n + nOverPow*fuseStruct%par%dPowLamb_dQbPowr)
          df(parIndex(iMaxWatr2))%SATAREA = dArea_dCrit*n/MPARAM%MAXWATR_2
        end associate
      endif

      if(comp_dflux)then
        ds_dw = 2._wp*MPARAM%QB_POWR*z*M_FLUX%SATAREA/sigma/w
        do iState=1,nState
          select case(cState(iState)%iSNAME)
            case(iopt_WATR_2,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B)
              dfx_dS(iState)%SATAREA = ds_dw
          end select
        enddo
      endif
    endif

   ! ------------------------------------------------------------------------------------------------
   ! ------------------------------------------------------------------------------------------------
   ! check processed surface runoff selection 
   CASE DEFAULT
    print *, "SMODL%iQSURF must be iopt_arno_x_vic, iopt_prms_varnt, or iopt_tmdl_param"
    STOP
  
  END SELECT  ! (different surface runoff options)

  ! ...and, compute surface runoff
  ! ------------------------------
  M_FLUX%QSURF = M_FLUX%EFF_PPT * M_FLUX%SATAREA
  if(comp_dflux) dfx_dS(:)%QSURF = M_FLUX%EFF_PPT * dfx_dS(:)%SATAREA

  ! Hold effective precipitation fixed. Its snow sensitivities belong to the caller.
  if(present(parIndex)) fuseStruct%adj%df_dPar(:)%QSURF = M_FLUX%EFF_PPT * fuseStruct%adj%df_dPar(:)%SATAREA

  end associate  ! end association with variables in the data structures
  END SUBROUTINE QSATEXCESS_DIFF

end module QSATEXCESS_DIFF_MODULE
