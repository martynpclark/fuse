module EVAP_LOWER_DIFF_MODULE
  use nrtype, only: wp,i4b,lgt
  use work_types, only: fuse_work
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use soil_partials_module, only: soilInputPartials,iPet
  implicit none
  private
  public :: EVAP_LOWER_DIFF

contains

  ! Martyn Clark, 2007. Evaluate after upper evaporation with the same
  ! derivative requests. Sequential demand depends on the upper flux.
  subroutine evap_lower_diff(fuseStruct,want_dflux,want_dpar,dCap2,rootCol,inputs)
    type(fuse_work), intent(inout) :: fuseStruct
    logical(lgt), optional, intent(in) :: want_dflux,want_dpar
    real(wp), optional, intent(in) :: dCap2(:)
    integer(i4b), optional, intent(in) :: rootCol
    type(soilInputPartials), optional, intent(inout) :: inputs
    integer(i4b) :: j,id,np
    logical :: states,params,roots,capped
    real(wp) :: pet,rate,cap,phi

    states=.false.
    params=.false.
    if(present(want_dflux)) states=want_dflux
    if(present(want_dpar)) params=want_dpar
    if(states)then
      if(.not.allocated(fuseStruct%adj%df_dS)) error stop 'evap_lower: missing state workspace'
      if(size(fuseStruct%adj%df_dS)/=NSTATE) error stop 'evap_lower: state dimension'
      fuseStruct%adj%df_dS%EVAP_2=0._wp
    endif
    if(params)then
      if(.not.allocated(fuseStruct%adj%df_dPar)) error stop 'evap_lower: missing parameter workspace'
      np=size(fuseStruct%adj%df_dPar)
      fuseStruct%adj%df_dPar%EVAP_2=0._wp
    endif
    if(present(inputs)) inputs%dEvap2=0._wp
    fuseStruct%step%flux%EVAP_2=0._wp
    ! For tension2_1 both evaporating stores are in the upper layer.
    if(SMODL%iARCH1==iopt_tension2_1) return
    associate(s=>fuseStruct%step%state1,q=>fuseStruct%step%flux,c=>fuseStruct%par%param_derive)
      select case(SMODL%iARCH2)
      case(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2)
        return
      case(iopt_tens2pll_2)
        id=iopt_TENS_2
        capped=.false.
      case(iopt_fixedsiz_2)
        id=iopt_WATR_2
        ! XTRY_2_STR uses the tension branch at equality. Above capacity
        ! TENS_2/MAXTENS_2 is identically one, so both partials cancel.
        capped=s%WATR_2>c%MAXTENS_2
      case default
        error stop 'evap_lower: unknown lower architecture'
      end select
      cap=c%MAXTENS_2
      phi=s%TENS_2/cap
      pet=fuseStruct%step%force%PET
      roots=SMODL%iESOIL==iopt_rootweight
      if(roots)then
        rate=pet*c%RTFRAC2
        if(present(inputs)) inputs%dEvap2(iPet)=c%RTFRAC2*phi
      else
        rate=pet-q%EVAP_1
        if(present(inputs)) inputs%dEvap2(iPet)=(1._wp-inputs%dEvap(iPet))*phi
      endif
      q%EVAP_2=rate*phi
      if(states)then
        associate(ds=>fuseStruct%adj%df_dS)
          if(.not.roots) ds%EVAP_2=-phi*ds%EVAP_1
          if(.not.capped)then
            do j=1,NSTATE
              if(CSTATE(j)%iSNAME==id) ds(j)%EVAP_2=rate/cap
            enddo
          endif
        end associate
      endif
      if(params)then
        if(.not.present(dCap2)) error stop 'evap_lower: missing capacity partials'
        if(size(dCap2)/=np) error stop 'evap_lower: parameter dimension'
        associate(dp=>fuseStruct%adj%df_dPar)
          if(.not.capped) dp%EVAP_2=-rate*phi/cap*dCap2
          if(roots)then
            if(.not.present(rootCol)) error stop 'evap_lower: missing RTFRAC1'
            if(rootCol<1.or.rootCol>np) error stop 'evap_lower: RTFRAC1 column'
            dp(rootCol)%EVAP_2=-pet*phi
          else
            dp%EVAP_2=dp%EVAP_2-phi*dp%EVAP_1
          endif
        end associate
      endif
    end associate
  end subroutine evap_lower_diff
end module EVAP_LOWER_DIFF_MODULE
