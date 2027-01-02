module QPERCOLATE_DIFF_module
  use nrtype, only: wp,i4b,lgt
  use work_types, only: fuse_work
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use par_derive_module, only: nParSoil,nSoilCap,iMaxWatr1,iMaxWatr2,iMaxTens1,iMaxFree1, &
                               iPercRte,iPercExp,iSacPmlt,iSacPexp
  use smoothers, only: sfrac,dsfrac,smooth_power,power_eps
  implicit none
  private
  public :: QPERCOLATE_DIFF

contains

  ! Martyn Clark, 2007. Percolation from the upper to the lower soil layer.
  ! Evaluate after XTRY_2_STR. Parameter partials hold the primitive stores
  ! fixed. Supply dCap and (for SAC) dQbsat_dPar from soilReferenceDeriv.
  subroutine qpercolate_diff(fuseStruct,want_dflux,parIndex,dCap,dQbsat_dPar)
    type(fuse_work), intent(inout) :: fuseStruct
    logical(lgt), optional, intent(in) :: want_dflux
    integer(i4b), optional, intent(in) :: parIndex(nParSoil)
    real(wp), optional, intent(in) :: dCap(:,:),dQbsat_dPar(:)
    real(wp), parameter :: ms=1.e-4_wp ! dimensional radicand in sfrac
    logical :: states,params,diagnostic
    integer(i4b) :: j,np,iw
    real(wp) :: chi,response,slope,dExponent,phi,dPhi_dF,dPhi_dC,dq_dF,dq_dC,dq_dW2
    real(wp) :: deficit,demand,factor,scale

    states=.false.
    if(present(want_dflux)) states=want_dflux
    params=present(parIndex)
    if(states)then
      if(.not.allocated(fuseStruct%adj%df_dS)) error stop 'qpercolate: missing state workspace'
      if(size(fuseStruct%adj%df_dS)/=NSTATE) error stop 'qpercolate: state dimension'
      fuseStruct%adj%df_dS%QPERC_12=0._wp
    endif
    if(params)then
      if(.not.allocated(fuseStruct%adj%df_dPar)) error stop 'qpercolate: missing parameter workspace'
      np=size(fuseStruct%adj%df_dPar)
      if(minval(parIndex)<0.or.maxval(parIndex)>np) error stop 'qpercolate: invalid soil map'
      if(SMODL%iQPERC/=iopt_perc_w2sat)then
        if(.not.present(dCap)) error stop 'qpercolate: missing capacity derivatives'
        if(any(shape(dCap)/=[np,nSoilCap])) error stop 'qpercolate: capacity dimensions'
      endif
      if(SMODL%iQPERC==iopt_perc_lower)then
        if(minval(parIndex([iMaxWatr2,iSacPmlt,iSacPexp]))<1) error stop 'qpercolate: invalid SAC map'
        if(.not.present(dQbsat_dPar)) error stop 'qpercolate: missing QBSAT derivatives'
        if(size(dQbsat_dPar)/=np) error stop 'qpercolate: QBSAT dimension'
      else
        if(minval(parIndex([iMaxWatr1,iPercRte,iPercExp]))<1) error stop 'qpercolate: invalid upper map'
      endif
      fuseStruct%adj%df_dPar%QPERC_12=0._wp
    endif

    associate(s=>fuseStruct%step%state1,q=>fuseStruct%step%flux,p=>fuseStruct%par%param_adjust, &
              c=>fuseStruct%par%param_derive)
      select case(SMODL%iQPERC)
      case(iopt_perc_w2sat)
        chi=s%WATR_1/p%MAXWATR_1
        if(params)then
          call smooth_power(chi,p%PERCEXP,power_eps,response,slope,dExponent)
          associate(dp=>fuseStruct%adj%df_dPar)
            dp(parIndex(iMaxWatr1))%QPERC_12=-p%PERCRTE*slope*chi/p%MAXWATR_1
            dp(parIndex(iPercRte))%QPERC_12=response
            dp(parIndex(iPercExp))%QPERC_12=p%PERCRTE*dExponent
          end associate
        else
          call smooth_power(chi,p%PERCEXP,power_eps,response,slope)
        endif
        q%QPERC_12=p%PERCRTE*response
        if(states)then
          do j=1,NSTATE
            if(CSTATE(j)%iSNAME==iopt_WATR_1) fuseStruct%adj%df_dS(j)%QPERC_12=p%PERCRTE*slope/p%MAXWATR_1
          enddo
        endif
        return

      case(iopt_perc_f2sat)
        ! Preserve the dimensional smoother. For F=FREE_1, C=MAXFREE_1,
        ! phi = max(0,C-smax(C-F,0,ms))/C. dsfrac omits the outer clip.
        phi=sfrac(s%FREE_1,c%MAXFREE_1,ms)
        response=phi**p%PERCEXP
        q%QPERC_12=p%PERCRTE*response
        if(.not.(states.or.params)) return
        ! On the clipped branch choose zero also at its endpoint. Avoid
        ! log(0) and raising zero to a negative power for fractional exponents.
        if(phi<=0._wp) return
        dPhi_dF=dsfrac(s%FREE_1,c%MAXFREE_1,ms)
        dPhi_dC=(1._wp-phi)/c%MAXFREE_1-dPhi_dF
        factor=p%PERCRTE*p%PERCEXP*phi**(p%PERCEXP-1._wp)
        dq_dF=factor*dPhi_dF
        dq_dC=factor*dPhi_dC
        dq_dW2=0._wp
        if(params)then
          fuseStruct%adj%df_dPar(parIndex(iPercRte))%QPERC_12=response
          fuseStruct%adj%df_dPar(parIndex(iPercExp))%QPERC_12=q%QPERC_12*log(phi)
        endif

      case(iopt_perc_lower)
        ! SAC demand depends on total lower-layer water and the baseflow
        ! at saturation. Both finite groundwater architectures are supported.
        if(.not.sac_percolation_compatible(SMODL%iARCH2)) error stop 'qpercolate: SAC requires finite groundwater'
        chi=s%WATR_2/p%MAXWATR_2
        deficit=max(0._wp,1._wp-chi)
        response=deficit**p%SACPEXP
        demand=1._wp+p%SACPMLT*response
        phi=s%FREE_1/c%MAXFREE_1
        q%QPERC_12=c%QBSAT*demand*phi
        if(.not.(states.or.params)) return
        dq_dF=c%QBSAT*demand/c%MAXFREE_1
        dq_dC=-dq_dF*phi
        scale=c%QBSAT*phi
        ! At saturation take the physical, below-capacity slope. SACPEXP
        ! has lower bound one in the FUSE parameter settings. Overfull
        ! trial states have no additional lower-layer demand.
        slope=0._wp
        dExponent=0._wp
        if(deficit>0._wp)then
          slope=p%SACPEXP*deficit**(p%SACPEXP-1._wp)
          dExponent=response*log(deficit)
        else if(chi==1._wp)then
          if(p%SACPEXP==1._wp) slope=1._wp
          if(p%SACPEXP<1._wp.and.scale*p%SACPMLT/=0._wp) &
            error stop 'qpercolate: singular SAC slope at saturation for SACPEXP < 1'
        endif
        dq_dW2=-scale*p%SACPMLT*slope/p%MAXWATR_2
        if(params)then
          ! MAXWATR_2 affects both QBSAT and the relative deficit.
          ! Differentiate the product directly, including at QBSAT=0.
          associate(dp=>fuseStruct%adj%df_dPar)
            dp%QPERC_12=demand*phi*dQbsat_dPar
            iw=parIndex(iMaxWatr2)
            dp(iw)%QPERC_12=dp(iw)%QPERC_12-chi*dq_dW2
            dp(parIndex(iSacPmlt))%QPERC_12=scale*response
            dp(parIndex(iSacPexp))%QPERC_12=scale*p%SACPMLT*dExponent
          end associate
        endif
      case default
        error stop 'qpercolate: unknown percolation option'
      end select

      ! Both remaining laws use free water. For a single upper store the
      ! reconstruction is max(0,WATR_1-MAXTENS_1). As in XTRY_2_STR the
      ! tension branch owns equality. An explicit FREE_1 is independent.
      diagnostic=SMODL%iARCH1==iopt_onestate_1.and.s%WATR_1>c%MAXTENS_1
      if(states)then
        do j=1,NSTATE
          select case(CSTATE(j)%iSNAME)
          case(iopt_WATR_1)
            if(diagnostic) fuseStruct%adj%df_dS(j)%QPERC_12=dq_dF
          case(iopt_FREE_1)
            fuseStruct%adj%df_dS(j)%QPERC_12=dq_dF
          case(iopt_WATR_2,iopt_TENS_2,iopt_FREE2A,iopt_FREE2B)
            fuseStruct%adj%df_dS(j)%QPERC_12=dq_dW2
          end select
        enddo
      endif
      if(params)then
        associate(dp=>fuseStruct%adj%df_dPar)
          dp%QPERC_12=dp%QPERC_12+dq_dC*dCap(:,iMaxFree1)
          if(diagnostic) dp%QPERC_12=dp%QPERC_12-dq_dF*dCap(:,iMaxTens1)
        end associate
      endif
    end associate
  end subroutine qpercolate_diff
end module QPERCOLATE_DIFF_module
