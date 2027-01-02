module soil_partials_module
  use nrtype, only: wp, i4b
  use work_types, only: fuse_work
  use multiparam_types, only: par_id
  use par_derive_module, only: soilParDeriv, nParSoil
  use model_defn, only: SMODL, nState
  use model_defnames, only: iopt_onestate_1, iopt_unlimpow_2, iopt_intflwnone, &
                             iopt_sequential, iopt_perc_w2sat
  implicit none
  private
  public :: soilParPartials, soilInputPartials, prepareSoilPartials, checkSoilPartials
  integer(i4b), parameter, public :: iEffPpt=1, iPet=2

  ! Columns follow listParam, including zero columns for non-soil parameters.
  ! The initial fields are fixed for a parameter set. The last two are trial outputs.
  type soilParPartials
    integer(i4b) :: parIndex(nParSoil)=0
    integer(i4b) :: runoffOption=0, referenceOption=0
    real(wp), allocatable :: dMaxTens1_dPar(:), dQbsat_dPar(:)
    real(wp), allocatable :: dG_dPar(:,:), dRunoff_dPar(:)
  end type

  ! Two independent forcing columns. All other soil fluxes have zero input partials.
  type soilInputPartials
    real(wp) :: dQsurf(2)=0._wp, dOflow(2)=0._wp, dEvap(2)=0._wp
    real(wp) :: dG(2,2)=0._wp, dRunoff(2)=0._wp
  end type

contains

  logical function supported()
    supported=nState==2 .and. SMODL%iARCH1==iopt_onestate_1 .and. SMODL%iARCH2==iopt_unlimpow_2 &
      .and. SMODL%iQINTF==iopt_intflwnone .and. SMODL%iESOIL==iopt_sequential .and. SMODL%iQPERC==iopt_perc_w2sat
  end function supported

  ! Call after par_derive for each new parameter set, never inside the solver iteration.
  subroutine prepareSoilPartials(work,listParam,par,ierr,message)
    type(fuse_work), intent(in) :: work
    type(par_id), intent(in) :: listParam(:)
    type(soilParPartials), intent(out) :: par
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message
    integer :: np

    np=size(listParam)
    ierr=20
    message='prepareSoilPartials/unsupported soil structure'
    if(.not.supported()) return
    message='prepareSoilPartials/expected one df_dPar record per parameter'
    if(.not.allocated(work%adj%df_dPar)) return
    if(size(work%adj%df_dPar)/=np) return
    allocate(par%dMaxTens1_dPar(np),par%dQbsat_dPar(np))
    call soilParDeriv(work%par,listParam,par%parIndex,par%dMaxTens1_dPar,par%dQbsat_dPar,ierr,message)
    if(ierr/=0) return
    par%runoffOption=SMODL%iQSURF
    par%referenceOption=SMODL%iQBSAT
    allocate(par%dG_dPar(nState,np),par%dRunoff_dPar(np))
    message=''
  end subroutine prepareSoilPartials

  subroutine checkSoilPartials(work,par)
    type(fuse_work), intent(in) :: work
    type(soilParPartials), optional, intent(in) :: par
    if(.not.supported()) error stop 'soil partials: unsupported soil structure'
    if(.not.present(par)) return
    if(.not.allocated(par%dG_dPar).or..not.allocated(work%adj%df_dPar)) error stop 'soil partials: missing setup'
    if(par%runoffOption/=SMODL%iQSURF.or.par%referenceOption/=SMODL%iQBSAT.or. &
       size(par%dG_dPar,2)/=size(work%adj%df_dPar)) error stop 'soil partials: repeat setup after configuration change'
  end subroutine checkSoilPartials
end module soil_partials_module
