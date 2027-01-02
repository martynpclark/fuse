module ASSIGN_STT_module

  implicit none
  private
  public :: ASSIGN_STT

contains

  SUBROUTINE ASSIGN_STT()
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Build an array of strings that list model states used for the current model
  !  configuration
  ! ---------------------------------------------------------------------------------------
  ! Modules Modified:
  ! -----------------
  ! Defines list and number of states in MODULE model_defn
  ! ---------------------------------------------------------------------------------------
  USE model_defn                                        ! model definition
  USE model_defnames
  IMPLICIT NONE
  ! ---------------------------------------------------------------------------------------
  integer(I4B), allocatable :: upper(:),lower(:)

  ! State layout is independent of which flux derivatives are enabled.
  select case(SMODL%iARCH1)
    case(iopt_tension2_1)
      upper=[iopt_TENS1A,iopt_TENS1B,iopt_FREE_1]
    case(iopt_tension1_1)
      upper=[iopt_TENS_1,iopt_FREE_1]
    case(iopt_onestate_1)
      upper=[iopt_WATR_1]
    case default
      error stop 'ASSIGN_STT: unknown upper architecture'
  end select
  select case(SMODL%iARCH2)
    case(iopt_tens2pll_2)
      lower=[iopt_TENS_2,iopt_FREE2A,iopt_FREE2B]
    case(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2,iopt_fixedsiz_2)
      lower=[iopt_WATR_2]
    case default
      error stop 'ASSIGN_STT: unknown lower architecture'
  end select
  NSTATE=size(upper)+size(lower)
  if(allocated(CSTATE)) deallocate(CSTATE)
  allocate(CSTATE(NSTATE))
  CSTATE%iSNAME=[upper,lower]
  END SUBROUTINE ASSIGN_STT

end module ASSIGN_STT_module
