module soil_evaluate_module
  use nrtype, only: wp
  use soil_partials_module, only: soilParPartials, soilInputPartials, prepareSoilPartials, iEffPpt, iPet
  use work_types, only: fuse_work
  use xtry_2_str_module, only: XTRY_2_STR
  use mod_derivs_diff_module, only: MOD_DERIVS_DIFF
  implicit none
  private
  public :: evaluate_soil, soilParPartials, soilInputPartials, prepareSoilPartials, iEffPpt, iPet

contains

  ! Instantaneous tendencies g(x) and optional state Jacobian dg/dx.
  ! The caller supplies parameters, forcing, effective precipitation and
  ! derivative workspace. This overwrites trial state1 and the soil fluxes
  ! in work. Use separate work for trials that must leave accepted data intact.
  ! Time integration, evaluation counters and acceptance belong to the caller.
  ! Prepare par once per parameter set. Request par, inputs and jac independently.
  ! Runoff is instantaneous supply to routing, before convolution.
  subroutine evaluate_soil(work, x, g, jac, par, inputs, dRunoff_dS)
    type(fuse_work), intent(inout) :: work
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: g(:)
    real(wp), intent(out), optional :: jac(:,:)

    type(soilParPartials), optional, intent(inout) :: par
    type(soilInputPartials), optional, intent(out) :: inputs
    real(wp), optional, intent(out) :: dRunoff_dS(:)

    if(present(dRunoff_dS))then
      if(.not.present(jac).or.size(dRunoff_dS)/=size(x)) error stop 'evaluate_soil: runoff state partials require jac'
    endif
    call XTRY_2_STR(x, work%step%state1)
    call MOD_DERIVS_DIFF(work,g,jac,par,inputs)
    if(present(dRunoff_dS))then
      associate(df=>work%adj%df_dS)
        dRunoff_dS=(df%QSURF+df%OFLOW_1)+df%QBASE_2
      end associate
    endif
  end subroutine evaluate_soil

end module soil_evaluate_module
