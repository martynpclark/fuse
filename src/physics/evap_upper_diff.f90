module EVAP_UPPER_DIFF_module
  use nrtype, only: wp,i4b,lgt
  use work_types, only: fuse_work
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use soil_partials_module, only: soilInputPartials,iPet
  use smoothers, only: smooth_fraction,evap_eps
  implicit none
  private
  public :: EVAP_UPPER_DIFF

contains

  ! Martyn Clark, 2007. Differentiable upper-layer evaporation.
  ! Keep the single-capacity interface for one-store callers. Supply both
  ! split capacity gradients for tension2_1 and the RTFRAC1 column for roots.
  subroutine evap_upper_diff(fuseStruct,want_dflux,dMaxTens1_dPar,inputs,dCapA,dCapB,rootCol)
    type(fuse_work), intent(inout) :: fuseStruct
    logical(lgt), optional, intent(in) :: want_dflux
    real(wp), optional, intent(in) :: dMaxTens1_dPar(:),dCapA(:),dCapB(:)
    type(soilInputPartials), optional, intent(inout) :: inputs
    integer(i4b), optional, intent(in) :: rootCol
    integer(i4b) :: j,id,np
    logical :: states,split,roots
    real(wp) :: pet,weightA,weightB,rateA,rateB,zA,zB,phiA,phiB,slopeA,slopeB,capA,dA,dB

    states=.false.
    if(present(want_dflux)) states=want_dflux
    split=SMODL%iARCH1==iopt_tension2_1
    roots=SMODL%iESOIL==iopt_rootweight
    if(.not.roots.and.SMODL%iESOIL/=iopt_sequential) error stop 'evap_upper: unknown evaporation option'
    if(states)then
      if(.not.allocated(fuseStruct%adj%df_dS)) error stop 'evap_upper: missing state workspace'
      if(size(fuseStruct%adj%df_dS)/=NSTATE) error stop 'evap_upper: state dimension'
    endif
    if(present(dMaxTens1_dPar))then
      if(.not.allocated(fuseStruct%adj%df_dPar)) error stop 'evap_upper: missing parameter workspace'
      np=size(fuseStruct%adj%df_dPar)
      if(size(dMaxTens1_dPar)/=np) error stop 'evap_upper: parameter dimension'
      if(split)then
        if(.not.present(dCapA).or..not.present(dCapB)) error stop 'evap_upper: missing split capacities'
        if(size(dCapA)/=np.or.size(dCapB)/=np) error stop 'evap_upper: split dimensions'
      endif
      if(roots)then
        if(.not.present(rootCol)) error stop 'evap_upper: missing RTFRAC1'
        if(rootCol<1.or.rootCol>np) error stop 'evap_upper: RTFRAC1 column'
      endif
    endif
    associate(s=>fuseStruct%step%state1,q=>fuseStruct%step%flux,c=>fuseStruct%par%param_derive)
      pet=fuseStruct%step%force%PET
      weightA=1._wp
      if(roots) weightA=fuseStruct%par%param_adjust%RTFRAC1
      rateA=pet*weightA
      ! Use total water in a single store. Clipping before smooth_fraction
      ! would introduce a spurious kink at field capacity.
      select case(SMODL%iARCH1)
      case(iopt_onestate_1)
        id=iopt_WATR_1
        capA=c%MAXTENS_1
        zA=s%WATR_1/capA
      case(iopt_tension1_1)
        id=iopt_TENS_1
        capA=c%MAXTENS_1
        zA=s%TENS_1/capA
      case(iopt_tension2_1)
        id=iopt_TENS1A
        capA=c%MAXTENS_1A
        zA=s%TENS_1A/capA
      case default
        error stop 'evap_upper: unknown upper architecture'
      end select
      call smooth_fraction(zA,evap_eps,phiA,slopeA)
      dA=rateA*(slopeA/capA)
      q%EVAP_1A=0._wp
      q%EVAP_1B=0._wp
      q%EVAP_1=rateA*phiA
      if(present(inputs))then
        inputs%dEvap=0._wp
        inputs%dEvap1A=0._wp
        inputs%dEvap1B=0._wp
        inputs%dEvap(iPet)=weightA*phiA
      endif
      if(split)then
        q%EVAP_1A=q%EVAP_1
        zB=s%TENS_1B/c%MAXTENS_1B
        call smooth_fraction(zB,evap_eps,phiB,slopeB)
        if(roots)then
          weightB=c%RTFRAC2
          rateB=pet*weightB
        else
          weightB=1._wp-phiA
          rateB=pet-q%EVAP_1A
        endif
        dB=rateB*(slopeB/c%MAXTENS_1B)
        q%EVAP_1B=rateB*phiB
        q%EVAP_1=q%EVAP_1A+q%EVAP_1B
        if(present(inputs))then
          inputs%dEvap1A=inputs%dEvap
          inputs%dEvap1B(iPet)=weightB*phiB
          inputs%dEvap=inputs%dEvap1A+inputs%dEvap1B
        endif
      endif

      ! Sequential demand in B inherits the negative of the A derivative.
      if(states)then
        associate(ds=>fuseStruct%adj%df_dS)
          ds%EVAP_1A=0._wp
          ds%EVAP_1B=0._wp
          ds%EVAP_1=0._wp
          do j=1,NSTATE
            if(CSTATE(j)%iSNAME==id) ds(j)%EVAP_1=dA
            if(split.and.CSTATE(j)%iSNAME==iopt_TENS1B) ds(j)%EVAP_1B=dB
          enddo
          if(split)then
            ds%EVAP_1A=ds%EVAP_1
            if(.not.roots) ds%EVAP_1B=ds%EVAP_1B-phiB*ds%EVAP_1A
            ds%EVAP_1=ds%EVAP_1A+ds%EVAP_1B
          endif
        end associate
      endif
      if(present(dMaxTens1_dPar))then
        associate(dp=>fuseStruct%adj%df_dPar)
          dp%EVAP_1A=0._wp
          dp%EVAP_1B=0._wp
          if(split)then
            dp%EVAP_1A=-dA*zA*dCapA
            dp%EVAP_1B=-dB*zB*dCapB
            if(roots)then
              dp(rootCol)%EVAP_1A=pet*phiA
              dp(rootCol)%EVAP_1B=-pet*phiB
            else
              dp%EVAP_1B=dp%EVAP_1B-phiB*dp%EVAP_1A
            endif
            dp%EVAP_1=dp%EVAP_1A+dp%EVAP_1B
          else
            dp%EVAP_1=-rateA*slopeA*zA/capA*dMaxTens1_dPar
            if(roots) dp(rootCol)%EVAP_1=pet*phiA
          endif
        end associate
      endif
    end associate
  end subroutine evap_upper_diff
end module EVAP_UPPER_DIFF_module
