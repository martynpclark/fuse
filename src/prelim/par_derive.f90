module PAR_DERIVE_module

  use nrtype, only: i4b, wp
  use work_types, only: fuse_param

  implicit none
  
  private
  public :: PAR_DERIVE, soilParDeriv, soilParIndex

  ! Locations in the soil parameter map, independent of the model parameter order.
  integer(i4b), parameter, public :: nParSoil=10
  integer(i4b), parameter, public :: iMaxWatr1=1, iMaxWatr2=2, iFracTen=3, iAxvBexp=4
  integer(i4b), parameter, public :: iPercRte=5, iPercExp=6, iBaseRte=7, iQbPowr=8
  integer(i4b), parameter, public :: iSareaMax=9, iLogLamb=10

contains

  subroutine par_derive(parStruct, physicsMode, ierr, message)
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

  type(fuse_param), intent(inout) :: parStruct
  character(*),     intent(in)    :: physicsMode
  integer(i4b),     intent(out)   :: ierr
  character(*),     intent(out)   :: message

  ierr=0
  message='par_derive/'
  
  parStruct%dPowLamb_dLogLamb = 0._wp
  parStruct%dPowLamb_dQbPowr  = 0._wp
  CALL BUCKETSIZE()        ! compute bucket size
  IF (SMODL%iQBSAT == iopt_direct_qbs .AND. SMODL%iQSURF /= iopt_tmdl_param) THEN
    ! Neither flux uses the index distribution. Clear values from earlier calls.
    DPARAM%POWLAMB = 0._wp
    DPARAM%MAXPOW  = 0._wp
  else if (physicsMode=='differentiable') then
    if (MPARAM%LOGLAMB<=3._wp .or. MPARAM%QB_POWR<1._wp) then
      ierr=20; message=trim(message)//'expected LOGLAMB > 3 and QB_POWR >= 1'; return
    endif
    ! Record the prescribed Weibull shape in the output and working parameters.
    MPARAM%TISHAPE = 2._wp
    parStruct%param_adjust%TISHAPE = MPARAM%TISHAPE
    call meanTiWeibull(MPARAM%LOGLAMB, MPARAM%QB_POWR, DPARAM%POWLAMB, &
                       parStruct%dPowLamb_dLogLamb, parStruct%dPowLamb_dQbPowr)
    DPARAM%MAXPOW  = 0._wp  ! unused for the unbounded Weibull distribution
  ELSE
    CALL MEAN_TIPOW()      ! mean of the power-transformed topo index
  ENDIF
  CALL QBSATURATN()        ! compute baseflow at saturation (used in the SAC percolation model)
  
  IF (SMODL%iESOIL.EQ.iopt_rootweight) DPARAM%RTFRAC2 = 1._WP - MPARAM%RTFRAC1
  
  parStruct%param_derive = DPARAM
  
  END SUBROUTINE PAR_DERIVE

  ! Mean of exp(zeta/n) for a shifted Weibull log index with shape 2.
  pure subroutine meanTiWeibull(logLamb,n,powLamb,dPow_dLogLamb,dPow_dn)
    use multiconst, only: pi
    real(wp), intent(in) :: logLamb, n
    real(wp), intent(out) :: powLamb, dPow_dLogLamb, dPow_dn
    real(wp) :: xi, scale, expXi, erfcXi, dPsi

    xi = (logLamb-3._wp)/(n*sqrt(pi))
    scale = exp(3._wp/n)
    expXi = exp(xi**2)
    erfcXi = erfc(-xi)
    powLamb = scale*(1._wp + sqrt(pi)*xi*expXi*erfcXi)

    ! Differentiate both the location factor and Psi, without dividing by xi.
    dPsi = sqrt(pi)*(1._wp+2._wp*xi**2)*expXi*erfcXi + 2._wp*xi
    dPow_dLogLamb = scale*dPsi/(n*sqrt(pi))
    dPow_dn = -(3._wp*powLamb/n + scale*dPsi*xi)/n
  end subroutine meanTiWeibull

  ! Map active soil parameters independently of the flux derivatives requested.
  subroutine soilParIndex(listParam, parIndex, ierr, message)
    use multiparam_types, only: par_id
    use model_defn, only: SMODL
    use model_defnames, only: iopt_direct_qbs, iopt_topmodel_q, iopt_unlimpow_2, &
                               iopt_arno_x_vic, iopt_prms_varnt, iopt_tmdl_param
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil), ierr
    character(*), intent(out) :: message

    character(9), parameter :: parName(nParSoil) = [character(9) :: &
      'MAXWATR_1', 'MAXWATR_2', 'FRACTEN', 'AXV_BEXP', 'PERCRTE', 'PERCEXP', 'BASERTE', 'QB_POWR', &
      'SAREAMAX', 'LOGLAMB']
    logical :: active(nParSoil)
    integer(i4b) :: iPar

    ierr=0
    message='soilParIndex/'
    parIndex=0

    if (SMODL%iARCH2/=iopt_unlimpow_2 .or. &
        (SMODL%iQBSAT/=iopt_direct_qbs .and. SMODL%iQBSAT/=iopt_topmodel_q)) then
      ierr=20; message=trim(message)//'unsupported groundwater option'; return
    endif

    ! Inactive parameters have index zero, even when supplied in listParam.
    active=.true.
    active([iAxvBexp,iSareaMax,iLogLamb])=.false.
    select case(SMODL%iQSURF)
      case(iopt_arno_x_vic);               active(iAxvBexp)=.true.
      case(iopt_prms_varnt);               active(iSareaMax)=.true.
      case(iopt_tmdl_param);               active(iLogLamb)=.true.
      case default
        ierr=20; message=trim(message)//'unknown surface runoff option'; return
    end select

    if (SMODL%iQBSAT==iopt_topmodel_q) active(iLogLamb)=.true.

    do iPar=1,nParSoil
      if (.not.active(iPar)) cycle
      if (count(listParam%parname==parName(iPar))/=1) then
        ierr=20; message=trim(message)//'missing or duplicate parameter '//parName(iPar); return
      endif
      parIndex(iPar)=findloc(listParam%parname,parName(iPar),dim=1)
    enddo

  end subroutine soilParIndex

  ! Partial derivatives of the derived coefficients for the two-store model.
  subroutine soilParDeriv(parStruct, listParam, parIndex, dMaxTens1_dPar, dQbsat_dPar, ierr, message)
    use multiparam_types, only: par_id
    use model_defn, only: SMODL
    use model_defnames, only: iopt_direct_qbs
    implicit none

    type(fuse_param), intent(in)  :: parStruct
    type(par_id),     intent(in)  :: listParam(:)
    integer(i4b),     intent(out) :: parIndex(nParSoil)
    real(wp),         intent(out) :: dMaxTens1_dPar(size(listParam)), dQbsat_dPar(size(listParam))
    integer(i4b),     intent(out) :: ierr
    character(*),     intent(out) :: message

    dMaxTens1_dPar=0._wp
    dQbsat_dPar=0._wp
    call soilParIndex(listParam,parIndex,ierr,message)
    if (ierr/=0) return

    ! MAXTENS_1 = FRACTEN * MAXWATR_1
    dMaxTens1_dPar(parIndex(iFracTen))  = parStruct%param_adjust%MAXWATR_1
    dMaxTens1_dPar(parIndex(iMaxWatr1)) = parStruct%param_adjust%FRACTEN

    ! With direct baseflow BASERTE is the reference rate itself.
    if (SMODL%iQBSAT==iopt_direct_qbs) then
      dQbsat_dPar(parIndex(iBaseRte)) = 1._wp
      return
    endif

    ! Derived reference rate. Reuse the Weibull moment partials from par_derive.
    associate(q0 => parStruct%param_derive%QBSAT, powLamb => parStruct%param_derive%POWLAMB, &
              n => parStruct%param_adjust%QB_POWR, ws => parStruct%param_adjust%MAXWATR_2)
      if (powLamb<=0._wp .or. n<1._wp .or. ws<=0._wp) then
        ierr=20; message='soilParDeriv/invalid TOPMODEL coefficients'; return
      endif
      ! Differentiate the product directly so that BASERTE may be zero.
      dQbsat_dPar(parIndex(iBaseRte))  = ((ws/1000._wp)/n)/(powLamb**n)
      dQbsat_dPar(parIndex(iMaxWatr2)) = q0/ws
      dQbsat_dPar(parIndex(iLogLamb))  = -q0*n*parStruct%dPowLamb_dLogLamb/powLamb
      dQbsat_dPar(parIndex(iQbPowr))   = -q0*(1._wp/n + log(powLamb) + n*parStruct%dPowLamb_dQbPowr/powLamb)
    end associate

  end subroutine soilParDeriv

end module PAR_DERIVE_module
