module Q_BASEFLOW_DIFF_module
  use nrtype, only: wp,i4b,lgt
  use work_types, only: fuse_work
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use par_derive_module, only: nParSoil,iQbPowr,iMaxWatr2,iBaseRte,iQbPrms,iQbRate2A,iQbRate2B
  use smoothers, only: smooth_power,power_eps
  implicit none
  private
  public :: Q_BASEFLOW_DIFF

contains

  ! Martyn Clark, 2007. Groundwater drainage at fixed primitive storage.
  ! Supply the map and reference-rate gradient from soilReferenceDeriv.
  ! Only unlimpow_2 uses QBSAT in the instantaneous discharge equation.
  subroutine q_baseflow_diff(fuseStruct,want_dflux,parIndex,dQbsat_dPar)
    type(fuse_work), intent(inout) :: fuseStruct
    logical(lgt), optional, intent(in) :: want_dflux
    integer(i4b), optional, intent(in) :: parIndex(nParSoil)
    real(wp), optional, intent(in) :: dQbsat_dPar(:)
    logical :: states,params
    integer(i4b) :: j,ip,iw,law
    real(wp) :: phi,dphi_dx,dphi_dp,dqb_dw,chi

    law=lowerDrainage(SMODL%iARCH2)
    states=.false.
    if(present(want_dflux)) states=want_dflux
    params=present(parIndex)
    if(states)then
      if(.not.allocated(fuseStruct%adj%df_dS)) error stop 'q_baseflow: missing state workspace'
      if(size(fuseStruct%adj%df_dS)/=NSTATE) error stop 'q_baseflow: state dimension'
      associate(ds=>fuseStruct%adj%df_dS)
        ds%QBASE_2=0._wp
        ds%QBASE_2A=0._wp
        ds%QBASE_2B=0._wp
      end associate
    endif
    if(params.neqv.present(dQbsat_dPar)) error stop 'q_baseflow: incomplete parameter request'
    if(params)then
      if(.not.allocated(fuseStruct%adj%df_dPar)) error stop 'q_baseflow: missing parameter workspace'
      if(size(dQbsat_dPar)/=size(fuseStruct%adj%df_dPar)) error stop 'q_baseflow: parameter size mismatch'
      if(minval(parIndex)<0.or.maxval(parIndex)>size(dQbsat_dPar)) error stop 'q_baseflow: invalid soil map'
      ip=parIndex(iQbPowr)
      iw=parIndex(iMaxWatr2)
      select case(law)
      case(drainParallel)
        if(min(parIndex(iQbRate2A),parIndex(iQbRate2B))<1) error stop 'q_baseflow: missing parallel rates'
      case(drainLinear)
        if(parIndex(iQbPrms)<1) error stop 'q_baseflow: missing QB_PRMS'
      case(drainRegularizedPower,drainPower)
        if(min(ip,iw,parIndex(iBaseRte))<1) error stop 'q_baseflow: missing power parameters'
      case default
        error stop 'q_baseflow: unsupported parameter derivatives'
      end select
      associate(dp=>fuseStruct%adj%df_dPar)
        dp%QBASE_2=0._wp
        dp%QBASE_2A=0._wp
        dp%QBASE_2B=0._wp
      end associate
    endif

    associate(s=>fuseStruct%step%state1,q=>fuseStruct%step%flux,p=>fuseStruct%par%param_adjust, &
              c=>fuseStruct%par%param_derive)
      q%QBASE_2A=0._wp
      q%QBASE_2B=0._wp
      select case(law)
      case(drainParallel)
        ! Explicit free-water stores are held fixed. Capacity allocation
        ! affects the SAC reference rate but has no direct discharge term.
        q%QBASE_2A=p%QBRATE_2A*s%FREE_2A
        q%QBASE_2B=p%QBRATE_2B*s%FREE_2B
        q%QBASE_2=q%QBASE_2A+q%QBASE_2B
        if(states)then
          associate(ds=>fuseStruct%adj%df_dS)
            do j=1,NSTATE
              select case(CSTATE(j)%iSNAME)
              case(iopt_FREE2A); ds(j)%QBASE_2A=p%QBRATE_2A
              case(iopt_FREE2B); ds(j)%QBASE_2B=p%QBRATE_2B
              end select
            enddo
            ds%QBASE_2=ds%QBASE_2A+ds%QBASE_2B
          end associate
        endif
        if(params)then
          associate(dp=>fuseStruct%adj%df_dPar)
            dp(parIndex(iQbRate2A))%QBASE_2A=s%FREE_2A
            dp(parIndex(iQbRate2B))%QBASE_2B=s%FREE_2B
            dp%QBASE_2=dp%QBASE_2A+dp%QBASE_2B
          end associate
        endif
        return

      case(drainLinear)
        ! q0=QB_PRMS*Sref and P_1(S/Sref)=S/Sref. Cancel Sref
        ! analytically, including in the partials. QB_POWR may still
        ! control TOPMODEL runoff and must not enter this drainage law.
        q%QBASE_2=p%QB_PRMS*s%WATR_2
        dqb_dw=p%QB_PRMS
        if(params) fuseStruct%adj%df_dPar(parIndex(iQbPrms))%QBASE_2=s%WATR_2

      case(drainRegularizedPower)
        ! Both direct and topography-derived reference rates. Add explicit
        ! exponent and storage-ratio terms to the cached QBSAT contribution.
        chi=s%WATR_2/p%MAXWATR_2
        if(params)then
          call smooth_power(chi,p%QB_POWR,power_eps,phi,dphi_dx,dphi_dp)
          associate(dp=>fuseStruct%adj%df_dPar)
            dp%QBASE_2=phi*dQbsat_dPar
            dp(ip)%QBASE_2=dp(ip)%QBASE_2+c%QBSAT*dphi_dp
            dp(iw)%QBASE_2=dp(iw)%QBASE_2-c%QBSAT*dphi_dx*chi/p%MAXWATR_2
          end associate
        else
          call smooth_power(chi,p%QB_POWR,power_eps,phi,dphi_dx)
        endif
        q%QBASE_2=c%QBSAT*phi
        if(states) dqb_dw=c%QBSAT*dphi_dx/p%MAXWATR_2

      case(drainPower)
        ! Retain the ordinary power law for the finite reservoir. The
        ! positive-exponent limit of chi**n log(chi) at zero is zero.
        chi=s%WATR_2/p%MAXWATR_2
        phi=chi**p%QB_POWR
        q%QBASE_2=p%BASERTE*phi
        if(params)then
          associate(dp=>fuseStruct%adj%df_dPar)
            dp(parIndex(iBaseRte))%QBASE_2=phi
            dp(iw)%QBASE_2=-p%QB_POWR*q%QBASE_2/p%MAXWATR_2
            if(chi>0._wp) dp(ip)%QBASE_2=q%QBASE_2*log(chi)
          end associate
        endif
        if(states)then
          if(chi>0._wp)then
            dqb_dw=p%BASERTE*p%QB_POWR*chi**(p%QB_POWR-1._wp)/p%MAXWATR_2
          else
            ! FUSE settings specify QB_POWR >= 1. At a dry boundary use
            ! the right derivative, including the linear limit at n=1.
            dqb_dw=0._wp
            if(p%QB_POWR==1._wp) dqb_dw=p%BASERTE/p%MAXWATR_2
            if(p%QB_POWR<1._wp.and.p%BASERTE/=0._wp) &
              error stop 'q_baseflow: singular dry fixedsiz_2 slope for QB_POWR < 1'
          endif
        endif

      case(drainHistorical)
        ! Historical forward-only option outside the compatible model set.
        q%QBASE_2=c%QBSAT*exp(-(1._wp-s%WATR_2/p%MAXWATR_2))
        if(states) error stop 'q_baseflow: unsupported topmdexp_2 derivatives'
      case default
        error stop 'q_baseflow: unknown groundwater architecture'
      end select
      if(states)then
        do j=1,NSTATE
          if(CSTATE(j)%iSNAME==iopt_WATR_2) fuseStruct%adj%df_dS(j)%QBASE_2=dqb_dw
        enddo
      endif
    end associate
  end subroutine q_baseflow_diff
end module Q_BASEFLOW_DIFF_module
