module Q_BASEFLOW_DIFF_module

  implicit none

  private
  public :: Q_BASEFLOW_DIFF

contains


  SUBROUTINE Q_BASEFLOW_DIFF(fuseStruct, want_dflux, parIndex, dQbsat_dPar)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes the baseflow from the lower soil layer
  ! ---------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE work_types, only: fuse_work                       ! fuse work type
  USE model_defn                                        ! model definition structure
  use par_derive_module, only: nParSoil, iQbPowr, iMaxWatr2
  use smoothers, only: smooth_power, power_eps
  USE model_defnames
  IMPLICIT NONE
  ! input-output
  type(fuse_work), intent(inout)         :: fuseStruct  ! fuse work structure
  logical(lgt), intent(in), optional     :: want_dflux  ! if we want flux derivatives
  ! Supply both outputs of soilParDeriv to request fixed-storage parameter partials.
  integer(i4b), intent(in), optional :: parIndex(nParSoil)
  real(wp), intent(in), optional :: dQbsat_dPar(:)
  ! derivatives
  logical(lgt)                           :: comp_dflux  ! flag to compute flux derivatives
  integer(i4b)                           :: iState      ! state index
  real(wp)                               :: phi, dphi_dx, dphi_dp
  real(wp)                               :: dqb_dw      ! derivative in baseflow flux w.r.t. water store
  ! -------------------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   TSTATE => fuseStruct%step%state1       , &  ! trial state variables (end of step)
   M_FLUX => fuseStruct%step%flux         , &  ! fluxes
   dfx_dS => fuseStruct%adj%df_dS         , &  ! deriv in fluxes w.r.t. states
   MPARAM => fuseStruct%par%param_adjust  , &  ! adjustable model parameters
   DPARAM => fuseStruct%par%param_derive    &  ! derived model parameters
   ) ! (associate)

  ! check the need to compute flux derivatives
  comp_dflux = .false.; if(present(want_dflux)) comp_dflux = want_dflux

  ! ---------------------------------------------------------------------------------------
  if(present(parIndex).neqv.present(dQbsat_dPar)) error stop "q_baseflow: incomplete parameter request"
  if(present(parIndex))then
    if(SMODL%iARCH2/=iopt_unlimpow_2) error stop "q_baseflow: parameter partials require unlimpow_2"
    if(.not.allocated(fuseStruct%adj%df_dPar)) error stop "q_baseflow: missing parameter workspace"
    if(size(dQbsat_dPar)/=size(fuseStruct%adj%df_dPar)) error stop "q_baseflow: parameter size mismatch"
    if(min(parIndex(iQbPowr),parIndex(iMaxWatr2))<1 .or. &
       maxval(parIndex)>size(dQbsat_dPar)) error stop "q_baseflow: invalid soil map"
  endif

  SELECT CASE(SMODL%iARCH2)
   
   ! --------------------------------------------------------------------------------------
   CASE(iopt_tens2pll_2) ! tension reservoir plus two parallel tanks
    M_FLUX%QBASE_2A = MPARAM%QBRATE_2A * TSTATE%FREE_2A    ! qbrate_2a is a fraction (T-1)
    M_FLUX%QBASE_2B = MPARAM%QBRATE_2B * TSTATE%FREE_2B    ! qbrate_2b is a fraction (T-1)
    M_FLUX%QBASE_2  = M_FLUX%QBASE_2A + M_FLUX%QBASE_2B    ! total baseflow
    if(comp_dflux) stop "q_baseflow: derivative not implemented yet for iopt_tens2pll_2"

   ! --------------------------------------------------------------------------------------
   CASE(iopt_unlimfrc_2) ! baseflow resvr of unlimited size (0-HUGE), frac rate
    M_FLUX%QBASE_2  = MPARAM%QB_PRMS * TSTATE%WATR_2       ! qb_prms is a fraction (T-1)
    if(comp_dflux) stop "q_baseflow: derivative not implemented yet for iopt_unlimfrc_2"
   
   ! --------------------------------------------------------------------------------------
   CASE(iopt_unlimpow_2) ! baseflow resvr of unlimited size (0-HUGE), power recession

    associate(qbsat=>DPARAM%QBSAT, w=>TSTATE%WATR_2, ws=>MPARAM%MAXWATR_2, p=>MPARAM%QB_POWR)
 
    ! ----- compute flux ------------------------------------------------------------------
    if(present(parIndex))then
      call smooth_power(w/ws, p, power_eps, phi, dphi_dx, dphi_dp)
      ! Start with the reference-rate contribution in every column. Add the
      ! explicit exponent and storage-ratio terms at fixed physical storage.
      associate(df => fuseStruct%adj%df_dPar, ip => parIndex(iQbPowr), iw => parIndex(iMaxWatr2))
        df(:)%QBASE_2 = phi*dQbsat_dPar
        df(ip)%QBASE_2 = df(ip)%QBASE_2 + qbsat*dphi_dp
        df(iw)%QBASE_2 = df(iw)%QBASE_2 - qbsat*dphi_dx*(w/ws)/ws
      end associate
    else
      call smooth_power(w/ws, p, power_eps, phi, dphi_dx)
    endif
    M_FLUX%QBASE_2 = qbsat*phi
    if(comp_dflux) dqb_dw = qbsat*dphi_dx/ws

    end associate
   
   ! --------------------------------------------------------------------------------------
   CASE(iopt_topmdexp_2) ! topmodel exponential reservoir (-HUGE to HUGE)
    M_FLUX%QBASE_2  = DPARAM%QBSAT * EXP( -(1. - TSTATE%WATR_2/MPARAM%MAXWATR_2) )
    if(comp_dflux) stop "q_baseflow: derivative not implemented yet for iopt_topmdexp_2"

   ! --------------------------------------------------------------------------------------
   CASE(iopt_fixedsiz_2) ! baseflow reservoir of fixed size
    M_FLUX%QBASE_2  = MPARAM%BASERTE * (TSTATE%WATR_2/MPARAM%MAXWATR_2)**MPARAM%QB_POWR
    if(comp_dflux) stop "q_baseflow: derivative not implemented yet for iopt_fixedsiz_2"
   
   ! --------------------------------------------------------------------------------------
   CASE DEFAULT
    print *, "SMODL%iARCH2 must be iopt_tens2pll_2, iopt_unlimfrc_2, iopt_unlimpow_2"
    print *, "  iopt_topmdexp_2, or iopt_fixedsiz_2"
    STOP
   ! --------------------------------------------------------------------------------------
  
  END SELECT
  ! ---------------------------------------------------------------------------------------
  
       ! populate derivative vector
  if(comp_dflux)then
    do iState=1,nState
      select case(cState(iState)%iSNAME)
       case (iopt_WATR_2); dfx_dS(iState)%QBASE_2 = dqb_dw ! exists if one state in the upper layer
      end select  ! no default needed
    end do ! looping through states
  endif

  end associate  ! end association with variables in the data structures
  END SUBROUTINE Q_BASEFLOW_DIFF

end module Q_BASEFLOW_DIFF_module
