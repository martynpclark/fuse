module PAR_DERIVE_module

  use nrtype, only: i4b, wp
  use work_types, only: fuse_param

  implicit none
  
  private
  public :: PAR_DERIVE, soilParDeriv, soilParIndex, soilCapacityDeriv, soilReferenceDeriv

  ! First dimension follows listParam, so each capacity gradient is contiguous.
  integer(i4b), parameter, public :: nSoilCap=8
  integer(i4b), parameter, public :: iMaxTens1=1, iMaxTens2=2, iMaxFree1=3, iMaxFree2=4
  integer(i4b), parameter, public :: iMaxTens1A=5, iMaxTens1B=6, iMaxFree2A=7, iMaxFree2B=8

  interface soilParDeriv
    module procedure soilParDerivFull, soilParDerivUpper
  end interface

  ! Locations in the soil parameter map, independent of the model parameter order.
  integer(i4b), parameter, public :: nParSoil=20
  integer(i4b), parameter, public :: iMaxWatr1=1, iMaxWatr2=2, iFracTen=3, iAxvBexp=4
  integer(i4b), parameter, public :: iPercRte=5, iPercExp=6, iBaseRte=7, iQbPowr=8
  integer(i4b), parameter, public :: iSareaMax=9, iLogLamb=10
  integer(i4b), parameter, public :: iFrchZne=11, iPercFrac=12, iFprimQb=13, iQbRate2A=14, iQbRate2B=15
  integer(i4b), parameter, public :: iQbPrms=16, iRtFrac1=17, iSacPmlt=18, iSacPexp=19, iIflwRte=20
  character(9), parameter, public :: soilParName(nParSoil) = [character(9) :: &
    'MAXWATR_1','MAXWATR_2','FRACTEN','AXV_BEXP','PERCRTE','PERCEXP','BASERTE','QB_POWR','SAREAMAX','LOGLAMB', &
    'FRCHZNE','PERCFRAC','FPRIMQB','QBRATE_2A','QBRATE_2B','QB_PRMS','RTFRAC1','SACPMLT','SACPEXP','IFLWRTE']

contains

  ! The topmodel_q enumeration label has no effect on the other groundwater laws.
  logical function usesSoilIndex()
    use model_defn, only: SMODL
    use model_defnames, only: iopt_tmdl_param, iopt_unlimpow_2, iopt_topmodel_q
    usesSoilIndex = SMODL%iQSURF==iopt_tmdl_param .or. &
                    (SMODL%iARCH2==iopt_unlimpow_2 .and. SMODL%iQBSAT==iopt_topmodel_q)
  end function usesSoilIndex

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
  IF ((SMODL%iQBSAT == iopt_direct_qbs .AND. SMODL%iQSURF /= iopt_tmdl_param) .OR. &
      (physicsMode=='differentiable' .and. .not.usesSoilIndex())) THEN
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
    use model_defnames, only: classifySoil, soilRejected, iopt_tension2_1, iopt_tens2pll_2, &
      iopt_unlimfrc_2, iopt_unlimpow_2, iopt_fixedsiz_2, iopt_arno_x_vic, iopt_prms_varnt, &
      iopt_perc_lower, iopt_rootweight, iopt_intflwsome
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil), ierr
    character(*), intent(out) :: message
    logical :: active(nParSoil)
    integer(i4b) :: iPar, j, status, column(nParSoil)
    character(160) :: reason

    ! Map compatible structures before their flux derivatives are enabled.
    ! On failure never expose a partially populated map or a previous mapping.
    parIndex=0
    ierr=20
    call classifySoil(SMODL,status,reason)
    if (status==soilRejected) then
      message='soilParIndex/'//trim(reason)
      return
    endif

    active=.false.
    active([iMaxWatr1,iMaxWatr2,iFracTen])=.true.
    active(iFrchZne)=SMODL%iARCH1==iopt_tension2_1
    select case(SMODL%iARCH2)
      case(iopt_tens2pll_2)
        active([iPercFrac,iFprimQb,iQbRate2A,iQbRate2B])=.true.
      case(iopt_unlimfrc_2)
        active(iQbPrms)=.true.
      case(iopt_unlimpow_2,iopt_fixedsiz_2)
        active([iBaseRte,iQbPowr])=.true.
    end select

    ! TOPMODEL runoff can require both parameters independently of baseflow.
    if (usesSoilIndex()) active([iLogLamb,iQbPowr])=.true.
    active(iAxvBexp)=SMODL%iQSURF==iopt_arno_x_vic
    active(iSareaMax)=SMODL%iQSURF==iopt_prms_varnt
    active(iRtFrac1)=SMODL%iESOIL==iopt_rootweight
    active(iIflwRte)=SMODL%iQINTF==iopt_intflwsome
    if (SMODL%iQPERC==iopt_perc_lower) then
      active([iSacPmlt,iSacPexp])=.true.
    else
      active([iPercRte,iPercExp])=.true.
    endif

    column=0
    do iPar=1,nParSoil
      if (.not.active(iPar)) cycle
      do j=1,size(listParam)
        if (listParam(j)%parname/=soilParName(iPar)) cycle
        if (column(iPar)/=0) then
          message='soilParIndex/duplicate parameter '//soilParName(iPar)
          return
        endif
        column(iPar)=j
      enddo
      if (column(iPar)==0) then
        message='soilParIndex/missing parameter '//soilParName(iPar)
        return
      endif
    enddo
    parIndex=column
    ierr=0
    message=''
  end subroutine soilParIndex

  ! Differentiate BUCKETSIZE at fixed physical parameters other than the
  ! requested column. This setup is available before flux activation.
  subroutine soilCapacityDeriv(parStruct,listParam,parIndex,dCap,ierr,message)
    use multiparam_types, only: par_id
    type(fuse_param), intent(in) :: parStruct
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil),ierr
    real(wp), intent(out) :: dCap(:,:)
    character(*), intent(out) :: message
    integer(i4b) :: it,ir,ip

    parIndex=0
    dCap=0._wp
    if (size(dCap,1)/=size(listParam).or.size(dCap,2)/=nSoilCap) then
      ierr=20
      message='soilCapacityDeriv/expected one row per parameter and one column per capacity'
      return
    endif
    call soilParIndex(listParam,parIndex,ierr,message)
    if (ierr/=0) return

    it=parIndex(iFracTen)
    ir=parIndex(iFrchZne)
    ip=parIndex(iFprimQb)
    associate(p=>parStruct%param_adjust)
      ! Both layers share FRACTEN. The complementary fractions sum to one.
      dCap(parIndex(iMaxWatr1),iMaxTens1)=p%FRACTEN
      dCap(parIndex(iMaxWatr2),iMaxTens2)=p%FRACTEN
      dCap(parIndex(iMaxWatr1),iMaxFree1)=1._wp-p%FRACTEN
      dCap(parIndex(iMaxWatr2),iMaxFree2)=1._wp-p%FRACTEN
      dCap(it,iMaxTens1)= p%MAXWATR_1
      dCap(it,iMaxTens2)= p%MAXWATR_2
      dCap(it,iMaxFree1)=-p%MAXWATR_1
      dCap(it,iMaxFree2)=-p%MAXWATR_2

      ! For child capacity f*C, differentiate as f*dC + C*df. Unused
      ! subdivisions remain zero and their split fractions are never read.
      if (ir>0) then
        dCap(:,iMaxTens1A)=p%FRCHZNE*dCap(:,iMaxTens1)
        dCap(:,iMaxTens1B)=(1._wp-p%FRCHZNE)*dCap(:,iMaxTens1)
        dCap(ir,iMaxTens1A)=p%FRACTEN*p%MAXWATR_1
        dCap(ir,iMaxTens1B)=-dCap(ir,iMaxTens1A)
      endif
      if (ip>0) then
        dCap(:,iMaxFree2A)=p%FPRIMQB*dCap(:,iMaxFree2)
        dCap(:,iMaxFree2B)=(1._wp-p%FPRIMQB)*dCap(:,iMaxFree2)
        dCap(ip,iMaxFree2A)=(1._wp-p%FRACTEN)*p%MAXWATR_2
        dCap(ip,iMaxFree2B)=-dCap(ip,iMaxFree2A)
      endif
    end associate
  end subroutine soilCapacityDeriv

  ! Retain the PJ2b vector interface for callers that need MAXTENS_1 only.
  subroutine soilParDerivUpper(parStruct,listParam,parIndex,dMaxTens1_dPar,dQbsat_dPar,ierr,message)
    use multiparam_types, only: par_id
    type(fuse_param), intent(in) :: parStruct
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil),ierr
    real(wp), intent(out) :: dMaxTens1_dPar(size(listParam)),dQbsat_dPar(size(listParam))
    character(*), intent(out) :: message
    real(wp) :: dCap(size(listParam),nSoilCap)

    call soilParDerivFull(parStruct,listParam,parIndex,dCap,dQbsat_dPar,ierr,message)
    dMaxTens1_dPar=dCap(:,iMaxTens1)
  end subroutine soilParDerivUpper

  subroutine soilParDerivFull(parStruct,listParam,parIndex,dCap,dQbsat_dPar,ierr,message)
    use multiparam_types, only: par_id
    type(fuse_param), intent(in) :: parStruct
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil),ierr
    real(wp), intent(out) :: dCap(:,:),dQbsat_dPar(size(listParam))
    character(*), intent(out) :: message
    real(wp) :: dPow(size(listParam))

    call soilReferenceDeriv(parStruct,listParam,parIndex,dCap,dPow,dQbsat_dPar,ierr,message)
  end subroutine soilParDerivFull

  ! After differentiable par_derive, assemble the gradients once for this
  ! parameter set. Availability of derived quantities does not enable fluxes.
  subroutine soilReferenceDeriv(parStruct,listParam,parIndex,dCap,dPow,dQ0,ierr,message)
    use multiparam_types, only: par_id
    use model_defn, only: SMODL
    use model_defnames, only: iopt_tens2pll_2, iopt_unlimfrc_2, iopt_fixedsiz_2, &
                               iopt_unlimpow_2, iopt_direct_qbs
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(fuse_param), intent(in) :: parStruct
    type(par_id), intent(in) :: listParam(:)
    integer(i4b), intent(out) :: parIndex(nParSoil),ierr
    real(wp), intent(out) :: dCap(:,:),dPow(:),dQ0(:)
    character(*), intent(out) :: message
    integer(i4b) :: iw,ia,ib,il,iexp
    real(wp) :: n,meanPower

    parIndex=0
    dCap=0._wp
    dPow=0._wp
    dQ0=0._wp
    if (size(dPow)/=size(listParam).or.size(dQ0)/=size(listParam)) then
      ierr=20
      message='soilReferenceDeriv/expected one derivative per parameter'
      return
    endif
    ! Also checks structural compatibility and the active parameter map.
    call soilCapacityDeriv(parStruct,listParam,parIndex,dCap,ierr,message)
    if (ierr/=0) return
    iw=parIndex(iMaxWatr2)
    il=parIndex(iLogLamb)
    iexp=parIndex(iQbPowr)
    associate(p=>parStruct%param_adjust, d=>parStruct%param_derive)
      ! TOPMODEL runoff needs the moment even with a non-TOPMODEL baseflow law.
      if (usesSoilIndex()) then
        meanPower=d%POWLAMB
        n=p%QB_POWR
        if (.not.all(ieee_is_finite([meanPower,n,p%MAXWATR_2,parStruct%dPowLamb_dLogLamb, &
            parStruct%dPowLamb_dQbPowr])).or.meanPower<=0._wp.or.n<1._wp.or.p%MAXWATR_2<=0._wp) then
          ierr=20
          message='soilReferenceDeriv/invalid TOPMODEL coefficients'
          parIndex=0
          dCap=0._wp
          return
        endif
        dPow(il)=parStruct%dPowLamb_dLogLamb
        dPow(iexp)=parStruct%dPowLamb_dQbPowr
      endif

      ! Differentiate QBSATURATN directly, including at zero depletion rates.
      select case(SMODL%iARCH2)
        case(iopt_tens2pll_2)
          ia=parIndex(iQbRate2A)
          ib=parIndex(iQbRate2B)
          ! Factor out total free capacity before differentiating the split.
          ! Subtracting the rates first avoids cancellation of separately
          ! rounded products and gives exact zero for equal depletion rates.
          dQ0=(p%FPRIMQB*p%QBRATE_2A+(1._wp-p%FPRIMQB)*p%QBRATE_2B)*dCap(:,iMaxFree2)
          dQ0(parIndex(iFprimQb))=(p%QBRATE_2A-p%QBRATE_2B)*d%MAXFREE_2
          dQ0(ia)=d%MAXFREE_2A
          dQ0(ib)=d%MAXFREE_2B
        case(iopt_unlimfrc_2)
          dQ0(parIndex(iQbPrms))=p%MAXWATR_2
          dQ0(iw)=p%QB_PRMS
        case(iopt_fixedsiz_2)
          dQ0(parIndex(iBaseRte))=1._wp
        case(iopt_unlimpow_2)
          if (SMODL%iQBSAT==iopt_direct_qbs) then
            dQ0(parIndex(iBaseRte))=1._wp
          else
            ! The exponent enters directly and through the Weibull moment.
            dQ0(parIndex(iBaseRte))=((p%MAXWATR_2/1000._wp)/n)/(meanPower**n)
            dQ0(iw)=d%QBSAT/p%MAXWATR_2
            dQ0(il)=-d%QBSAT*n*dPow(il)/meanPower
            dQ0(iexp)=-d%QBSAT*(1._wp/n+log(meanPower)+n*dPow(iexp)/meanPower)
          endif
      end select
    end associate
  end subroutine soilReferenceDeriv

end module PAR_DERIVE_module
