module PAR_DERIVE_module

  use nrtype, only: i4b, wp
  use work_types, only: fuse_param

  implicit none
  
  private
  public :: PAR_DERIVE, soilParDeriv

  ! Locations in the soil parameter map, independent of the model parameter order.
  integer(i4b), parameter, public :: nParSoil=11
  integer(i4b), parameter, public :: iMaxWatr1=1, iMaxWatr2=2, iFracTen=3, iAxvBexp=4
  integer(i4b), parameter, public :: iPercRte=5, iPercExp=6, iBaseRte=7, iQbPowr=8
  integer(i4b), parameter, public :: iSareaMax=9, iLogLamb=10, iTiShape=11

contains

  SUBROUTINE PAR_DERIVE(parStruct)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes derived model parameters (bucket sizes, etc.)
  ! ---------------------------------------------------------------------------------------
  ! Modules Modified:
  ! -----------------
  ! MODULE multiparam -- model parameters stored in MODULE multiparam
  ! ---------------------------------------------------------------------------------------
  
  ! model definition structures
  USE model_defn, ONLY: SMODL
  USE model_defnames

  ! shared data
  USE multiparam, ONLY: MPARAM, DPARAM  ! model parameter structures
  
  IMPLICIT NONE

  type(fuse_param), intent(inout)  :: parStruct
  
  CALL BUCKETSIZE()        ! compute bucket size
  IF (SMODL%iQBSAT == iopt_direct_qbs .AND. SMODL%iQSURF /= iopt_tmdl_param) THEN
    ! Neither flux uses the index distribution. Clear values from earlier calls.
    DPARAM%POWLAMB = 0._wp
    DPARAM%MAXPOW  = 0._wp
  ELSE
    CALL MEAN_TIPOW()      ! mean of the power-transformed topo index
  ENDIF
  CALL QBSATURATN()        ! compute baseflow at saturation (used in the SAC percolation model)
  
  IF (SMODL%iESOIL.EQ.iopt_rootweight) DPARAM%RTFRAC2 = 1._WP - MPARAM%RTFRAC1
  
  parStruct%param_derive = DPARAM
  
  END SUBROUTINE PAR_DERIVE

  ! Partial derivatives of the derived coefficients for the two-store model.
  subroutine soilParDeriv(parStruct, listParam, parIndex, dMaxTens1_dPar, dQbsat_dPar, ierr, message)
    use multiparam_types, only: par_id
    use model_defn, only: SMODL
    use model_defnames, only: iopt_direct_qbs, iopt_unlimpow_2, iopt_arno_x_vic, iopt_prms_varnt, &
                               iopt_tmdl_param, iopt_tmdl_weib
    implicit none

    type(fuse_param), intent(in)  :: parStruct
    type(par_id),     intent(in)  :: listParam(:)
    integer(i4b),     intent(out) :: parIndex(nParSoil)
    real(wp),         intent(out) :: dMaxTens1_dPar(size(listParam)), dQbsat_dPar(size(listParam))
    integer(i4b),     intent(out) :: ierr
    character(*),     intent(out) :: message

    character(9), parameter :: parName(nParSoil) = [character(9) :: &
      'MAXWATR_1', 'MAXWATR_2', 'FRACTEN', 'AXV_BEXP', 'PERCRTE', 'PERCEXP', 'BASERTE', 'QB_POWR', &
      'SAREAMAX', 'LOGLAMB', 'TISHAPE']
    logical :: active(nParSoil)
    integer(i4b) :: iPar

    ierr=0
    message='soilParDeriv/'
    parIndex=0
    dMaxTens1_dPar=0._wp
    dQbsat_dPar=0._wp

    if (SMODL%iARCH2/=iopt_unlimpow_2 .or. SMODL%iQBSAT/=iopt_direct_qbs) then
      ierr=20; message=trim(message)//'expected unlimpow_2 with direct_qbs'; return
    endif

    ! Inactive parameters have index zero, even when supplied in listParam.
    active=.true.
    active([iAxvBexp,iSareaMax,iLogLamb,iTiShape])=.false.
    select case(SMODL%iQSURF)
      case(iopt_arno_x_vic);               active(iAxvBexp)=.true.
      case(iopt_prms_varnt);               active(iSareaMax)=.true.
      case(iopt_tmdl_param,iopt_tmdl_weib); active([iLogLamb,iTiShape])=.true.
      case default
        ierr=20; message=trim(message)//'unknown surface runoff option'; return
    end select

    do iPar=1,nParSoil
      if (.not.active(iPar)) cycle
      if (count(listParam%parname==parName(iPar))/=1) then
        ierr=20; message=trim(message)//'missing or duplicate parameter '//parName(iPar); return
      endif
      parIndex(iPar)=findloc(listParam%parname,parName(iPar),dim=1)
    enddo

    ! MAXTENS_1 = FRACTEN * MAXWATR_1
    dMaxTens1_dPar(parIndex(iFracTen))  = parStruct%param_adjust%MAXWATR_1
    dMaxTens1_dPar(parIndex(iMaxWatr1)) = parStruct%param_adjust%FRACTEN

    ! QBSAT = BASERTE
    dQbsat_dPar(parIndex(iBaseRte)) = 1._wp

  end subroutine soilParDeriv

end module PAR_DERIVE_module
