module MOD_DERIVS_DIFF_module

  use soil_partials_module, only: soilParPartials, soilInputPartials, checkSoilPartials, iEffPpt
  USE nrtype
  USE work_types, only: fuse_work
  use par_derive_module, only: nParSoil, iMaxTens1
  USE qsatexcess_diff_module, only: qsatexcess_diff
  USE evap_upper_diff_module, only: evap_upper_diff
  USE evap_lower_diff_module, only: evap_lower_diff
  USE qinterflow_diff_module, only: qinterflow_diff
  USE qpercolate_diff_module, only: qpercolate_diff
  USE q_baseflow_diff_module, only: q_baseflow_diff
  USE q_misscell_diff_module, only: q_misscell_diff
  USE mstate_rhs_diff_module, only: mstate_rhs_diff

  implicit none

  private
  public :: MOD_DERIVS_DIFF

contains

  SUBROUTINE MOD_DERIVS_DIFF(fuseStruct, g_x, J_g, par, inputs)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified to include snow model by Brian Henn, 6/2013
  ! Modified to include analytical derivatives by Martyn Clark, 12/2025
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! compute the time derivative (dx/dt) of all model states (x)
  ! --------------------------------------------------------------------------------------
  implicit none
  ! input
  type(fuse_work) , intent(inout)            :: fuseStruct  ! fuse work structure
  ! output
  real(wp)        , intent(out)              :: g_x(:)      ! dx/dt=g(x)
  real(wp)        , intent(out)  , optional  :: J_g(:,:)    ! flux Jacobian matrix
  type(soilParPartials), optional, intent(inout) :: par
  type(soilInputPartials), optional, intent(out) :: inputs
  ! internal
  logical(lgt)                               :: comp_dflux  ! flag to compute flux derivatives
  ! --------------------------------------------------------------------------------------

  ! check if Jacobian is desired
  comp_dflux = present(J_g)

  if(present(par).or.present(inputs)) call checkSoilPartials(fuseStruct,par)

  ! The single-layer flux routines write only their active state columns.
  if(comp_dflux)then
    fuseStruct%adj%df_dS%EVAP_1=0._wp
    fuseStruct%adj%df_dS%QPERC_12=0._wp
    fuseStruct%adj%df_dS%QBASE_2=0._wp
  endif
  if(present(par))then
    call computeFluxes(par%parIndex,par%dCap_dPar(:,iMaxTens1),par%dQbsat_dPar)
  else
    call computeFluxes()
  endif
  call mstate_rhs_diff(fuseStruct,g_x,J_g,par,inputs)

  contains

    ! Forward absent arguments so every request uses the same flux sequence.
    subroutine computeFluxes(parIndex,dMaxTens1_dPar,dQbsat_dPar)
      integer(i4b), optional, intent(in) :: parIndex(nParSoil)
      real(wp), optional, intent(in) :: dMaxTens1_dPar(:), dQbsat_dPar(:)

      call qsatexcess_diff(fuseStruct,comp_dflux,parIndex)
      if(present(inputs)) inputs%dQsurf(iEffPpt)=fuseStruct%step%flux%SATAREA
      call evap_upper_diff(fuseStruct,comp_dflux,dMaxTens1_dPar,inputs)
      call evap_lower_diff(fuseStruct,comp_dflux,present(parIndex))
      call qinterflow_diff(fuseStruct,comp_dflux)
      call qpercolate_diff(fuseStruct,comp_dflux,parIndex)
      call q_baseflow_diff(fuseStruct,comp_dflux,parIndex,dQbsat_dPar)
      call q_misscell_diff(fuseStruct,comp_dflux,parIndex,inputs)
      if(present(parIndex))then
        ! Leave the snow-derived EFF_PPT sensitivities intact.
        fuseStruct%adj%df_dPar%QINTF_1=0._wp
        fuseStruct%adj%df_dPar%QBASE_2A=0._wp
        fuseStruct%adj%df_dPar%QBASE_2B=0._wp
      endif
    end subroutine computeFluxes

  END SUBROUTINE MOD_DERIVS_DIFF

end module MOD_DERIVS_DIFF_module
