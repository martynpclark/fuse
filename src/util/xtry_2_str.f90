MODULE XTRY_2_STR_MODULE
IMPLICIT NONE
CONTAINS
SUBROUTINE XTRY_2_STR(X_TRY,TMPSTR,derived,dState_dS,dState_dPar,dCap_dPar)
! ---------------------------------------------------------------------------------------
! Creator:
! --------
! Martyn Clark, 2007
! ---------------------------------------------------------------------------------------
! Purpose:
! --------
! Populate the temporary state structure with values of X_TRY
! ---------------------------------------------------------------------------------------
! Modules Modified:
! -----------------
! Temporary model states updated in MODULE multistate
! ---------------------------------------------------------------------------------------
USE nrtype                                            ! Numerical Recipes data types
USE model_defn, ONLY: CSTATE,NSTATE,SMODL             ! model definitions
USE model_defnames
USE multistate, ONLY: STATEV                          ! model states
USE multiparam_types, ONLY: PARDVD
USE par_derive_module, ONLY: iMaxTens1,iMaxTens2,nSoilCap
USE multiparam, ONLY: DPARAM                          ! model parameters
IMPLICIT NONE
! input
REAL(WP), DIMENSION(:), INTENT(IN)     :: X_TRY       ! vector of model states
! output
TYPE(STATEV), INTENT(OUT)              :: TMPSTR      ! temporary state structure
! Optional local capacities and gradients from soilCapacityDeriv.
! Each output element holds all reconstructed fields for one independent
! state (CSTATE order) or one parameter (listParam order, fixed X_TRY).
TYPE(PARDVD), OPTIONAL, INTENT(IN) :: derived
TYPE(STATEV), OPTIONAL, INTENT(OUT) :: dState_dS(:),dState_dPar(:)
REAL(WP), OPTIONAL, INTENT(IN) :: dCap_dPar(:,:)
! internal
REAL(WP) :: cap1,cap2
TYPE(STATEV), PARAMETER :: zero=STATEV(0._wp,0._wp,0._wp,0._wp,0._wp,0._wp, &
                                      0._wp,0._wp,0._wp,0._wp,0._wp,0._wp)
INTEGER(I4B)                           :: ISTT        ! loop through model states
REAL(WP),PARAMETER::missingValue=-9999._wp
! ---------------------------------------------------------------------------------------
! (A) POPULATE THE TEMPORARY STATE STRUCTURE WITH VALUES OF XSTATE
! ---------------------------------------------------------------------------------------
cap1=0._wp
cap2=0._wp
IF (PRESENT(derived)) THEN
 IF (SMODL%iARCH1==iopt_onestate_1) cap1=derived%MAXTENS_1
 IF (SMODL%iARCH2/=iopt_tens2pll_2) cap2=derived%MAXTENS_2
ELSE
 IF (SMODL%iARCH1==iopt_onestate_1) cap1=DPARAM%MAXTENS_1
 IF (SMODL%iARCH2/=iopt_tens2pll_2) cap2=DPARAM%MAXTENS_2
ENDIF
IF (PRESENT(dState_dS)) THEN
 IF (SIZE(dState_dS)/=NSTATE) ERROR STOP 'XTRY_2_STR: state dimension'
 dState_dS=zero
ENDIF
IF (PRESENT(dState_dPar)) THEN
 IF (.NOT.PRESENT(dCap_dPar)) ERROR STOP 'XTRY_2_STR: missing capacity derivatives'
 IF (SIZE(dCap_dPar,1)/=SIZE(dState_dPar).OR.SIZE(dCap_dPar,2)/=nSoilCap) &
   ERROR STOP 'XTRY_2_STR: capacity dimensions'
 dState_dPar=zero
ENDIF
DO ISTT=1,NSTATE
 SELECT CASE(CSTATE(ISTT)%iSNAME)
  CASE (iopt_TENS1A)
   TMPSTR%TENS_1A = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%TENS_1A=1._wp
  CASE (iopt_TENS1B)
   TMPSTR%TENS_1B = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%TENS_1B=1._wp
  CASE (iopt_TENS_1)
   TMPSTR%TENS_1 = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%TENS_1=1._wp
  CASE (iopt_FREE_1)
   TMPSTR%FREE_1 = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%FREE_1=1._wp
  CASE (iopt_WATR_1)
   TMPSTR%WATR_1 = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%WATR_1=1._wp
  CASE (iopt_TENS_2)
   TMPSTR%TENS_2 = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%TENS_2=1._wp
  CASE (iopt_FREE2A)
   TMPSTR%FREE_2A = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%FREE_2A=1._wp
  CASE (iopt_FREE2B)
   TMPSTR%FREE_2B = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%FREE_2B=1._wp
  CASE (iopt_WATR_2)
   TMPSTR%WATR_2 = X_TRY(ISTT)
   IF (PRESENT(dState_dS)) dState_dS(ISTT)%WATR_2=1._wp
 END SELECT
END DO  ! istt
! ---------------------------------------------------------------------------------------
! (B) ESTIMATE THE "STATES" THAT ARE NOT REALLY STATES
! ---------------------------------------------------------------------------------------
SELECT CASE(SMODL%iARCH1)  ! (upper layer architecture)
 CASE(iopt_onestate_1) ! upper layer defined by a single state variable
  TMPSTR%TENS_1A = missingValue                              ! 1st tension store (undefined)
  TMPSTR%TENS_1B = missingValue                              ! 2nd tension store (undefined)
  TMPSTR%TENS_1  = MIN(TMPSTR%WATR_1, cap1)      ! tension storage
  TMPSTR%FREE_1  = MAX(0._wp, TMPSTR%WATR_1 - cap1) ! free storage
 CASE(iopt_tension1_1) ! upper layer broken up into tension and free storage
  TMPSTR%TENS_1A = missingValue                              ! 1st tension store (undefined)
  TMPSTR%TENS_1B = missingValue                              ! 2nd tension store (undefined)
  TMPSTR%WATR_1  = TMPSTR%TENS_1 + TMPSTR%FREE_1             ! total storage
 CASE(iopt_tension2_1) ! tension storage sub-divided into recharge and excess
  TMPSTR%TENS_1  = TMPSTR%TENS_1A + TMPSTR%TENS_1B           ! tension storage
  TMPSTR%WATR_1  = TMPSTR%TENS_1  + TMPSTR%FREE_1            ! total storage
 CASE DEFAULT       ! (error check)
  print *, "MDEFN(IMOD)%iARCH1 must be iopt_tension2_1, iopt_tension1_1, or iopt_onestate_1"
  STOP
END SELECT  ! (upper layer architechure)
! ---------------------------------------------------------------------------------------
SELECT CASE(SMODL%iARCH2)  ! (lower layer architecture)
 CASE(iopt_tens2pll_2) ! tension reservoir plus two parallel tanks
  TMPSTR%FREE_2  = TMPSTR%FREE_2A + TMPSTR%FREE_2B           ! free storage
  TMPSTR%WATR_2  = TMPSTR%TENS_2  + TMPSTR%FREE_2            ! total storage
 CASE(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2,iopt_fixedsiz_2) ! single baseflow reservoir
  TMPSTR%TENS_2  = MIN(TMPSTR%WATR_2, cap2)      ! tension storage
  TMPSTR%FREE_2  = MAX(0._wp, TMPSTR%WATR_2 - cap2) ! free storage
  TMPSTR%FREE_2A = missingValue                              ! primary reservoir (undefined) 
  TMPSTR%FREE_2B = missingValue                              ! secondary reservoir (undefined)
 CASE DEFAULT       ! (error check)
  print *, "MDEFN(IMOD)%ARCH2 must be 'tens2pll_2', 'unlimfrc_2', 'unlimpow_2'"
  print *, "  'topmdexp_2', or 'fixedsiz_2'"
  STOP
END SELECT
! ---------------------------------------------------------------------------------------
! (C) Differentiate the reconstruction, including the sums of explicit stores.
! Unused fields have zero derivatives. At WATR=MAXTENS the split has no
! unique derivative. Use the tension branch for BOTH Jacobians (decreasing
! water or increasing capacity), so dTENS + dFREE = dWATR also at equality.
IF (PRESENT(dState_dS)) THEN
 IF (SMODL%iARCH1==iopt_onestate_1) THEN
  IF (TMPSTR%WATR_1<=cap1) THEN
   dState_dS%TENS_1=dState_dS%WATR_1
  ELSE
   dState_dS%FREE_1=dState_dS%WATR_1
  ENDIF
 ELSE
  IF (SMODL%iARCH1==iopt_tension2_1) dState_dS%TENS_1=dState_dS%TENS_1A+dState_dS%TENS_1B
  dState_dS%WATR_1=dState_dS%TENS_1+dState_dS%FREE_1
 ENDIF
 IF (SMODL%iARCH2==iopt_tens2pll_2) THEN
  dState_dS%FREE_2=dState_dS%FREE_2A+dState_dS%FREE_2B
  dState_dS%WATR_2=dState_dS%TENS_2+dState_dS%FREE_2
 ELSEIF (TMPSTR%WATR_2<=cap2) THEN
  dState_dS%TENS_2=dState_dS%WATR_2
 ELSE
  dState_dS%FREE_2=dState_dS%WATR_2
 ENDIF
ENDIF
! Explicit stores and their sums are independent of the capacities at fixed X_TRY.
IF (PRESENT(dState_dPar)) THEN
 IF (SMODL%iARCH1==iopt_onestate_1.AND.TMPSTR%WATR_1>cap1) THEN
  dState_dPar%TENS_1= dCap_dPar(:,iMaxTens1)
  dState_dPar%FREE_1=-dCap_dPar(:,iMaxTens1)
 ENDIF
 IF (SMODL%iARCH2/=iopt_tens2pll_2.AND.TMPSTR%WATR_2>cap2) THEN
  dState_dPar%TENS_2= dCap_dPar(:,iMaxTens2)
  dState_dPar%FREE_2=-dCap_dPar(:,iMaxTens2)
 ENDIF
ENDIF
END SUBROUTINE XTRY_2_STR
END MODULE XTRY_2_STR_MODULE
