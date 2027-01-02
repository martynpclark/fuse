module QINTERFLOW_DIFF_module
  use nrtype, only: wp,i4b,lgt
  use work_types, only: fuse_work
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use par_derive_module, only: nParSoil,nSoilCap,iMaxTens1,iMaxFree1,iIflwRte
  implicit none
  private
  public :: QINTERFLOW_DIFF

contains

  ! Martyn Clark, 2007. Interflow from upper-layer free water.
  ! Call after XTRY_2_STR. Supply parIndex and dCap from soilCapacityDeriv
  ! for partials at fixed primitive storage and forcing.
  subroutine qinterflow_diff(fuseStruct,want_dflux,parIndex,dCap)
    type(fuse_work), intent(inout) :: fuseStruct
    logical(lgt), optional, intent(in) :: want_dflux
    integer(i4b), optional, intent(in) :: parIndex(nParSoil)
    real(wp), optional, intent(in) :: dCap(:,:)
    integer(i4b) :: j,np,ir
    logical :: states,diagnostic
    real(wp) :: phi,slope

    states=.false.
    if(present(want_dflux)) states=want_dflux
    if(states)then
      if(.not.allocated(fuseStruct%adj%df_dS)) error stop 'qinterflow: missing state workspace'
      if(size(fuseStruct%adj%df_dS)/=NSTATE) error stop 'qinterflow: state dimension'
      fuseStruct%adj%df_dS%QINTF_1=0._wp
    endif
    if(present(parIndex))then
      if(.not.allocated(fuseStruct%adj%df_dPar)) error stop 'qinterflow: missing parameter workspace'
      np=size(fuseStruct%adj%df_dPar)
      fuseStruct%adj%df_dPar%QINTF_1=0._wp
    endif

    select case(SMODL%iQINTF)
    case(iopt_intflwnone)
      ! Neither IFLWRTE nor free-water capacity is needed in this branch.
      fuseStruct%step%flux%QINTF_1=0._wp
      return
    case(iopt_intflwsome)
      if(present(parIndex))then
        ir=parIndex(iIflwRte)
        if(ir<1.or.ir>np) error stop 'qinterflow: invalid IFLWRTE column'
        if(.not.present(dCap)) error stop 'qinterflow: missing capacity derivatives'
        if(any(shape(dCap)/=[np,nSoilCap])) error stop 'qinterflow: capacity dimensions'
      endif
    case default
      error stop 'qinterflow: unknown interflow option'
    end select

    associate(s=>fuseStruct%step%state1,c=>fuseStruct%par%param_derive,k=>fuseStruct%par%param_adjust%IFLWRTE)
      phi=s%FREE_1/c%MAXFREE_1
      fuseStruct%step%flux%QINTF_1=k*phi
      if(.not.states.and..not.present(parIndex)) return

      ! For onestate_1, FREE_1=max(0,WATR_1-MAXTENS_1). As in XTRY_2_STR
      ! use the tension branch at equality. An explicit FREE_1 is independent
      ! of capacity and retains its state slope even when empty.
      diagnostic=SMODL%iARCH1==iopt_onestate_1.and.s%WATR_1>c%MAXTENS_1
      slope=k/c%MAXFREE_1
      if(states)then
        do j=1,NSTATE
          select case(CSTATE(j)%iSNAME)
          case(iopt_WATR_1)
            if(diagnostic) fuseStruct%adj%df_dS(j)%QINTF_1=slope
          case(iopt_FREE_1)
            fuseStruct%adj%df_dS(j)%QINTF_1=slope
          end select
        enddo
      endif
      if(present(parIndex))then
        ! dQ = phi dk + slope (dFREE_1 - phi dMAXFREE_1).
        ! Evaluate the rate partial directly, including at k=0.
        associate(dp=>fuseStruct%adj%df_dPar)
          dp%QINTF_1=-phi*dCap(:,iMaxFree1)
          if(diagnostic) dp%QINTF_1=dp%QINTF_1-dCap(:,iMaxTens1)
          dp%QINTF_1=slope*dp%QINTF_1
          dp(ir)%QINTF_1=phi
        end associate
      endif
    end associate
  end subroutine qinterflow_diff
end module QINTERFLOW_DIFF_module
