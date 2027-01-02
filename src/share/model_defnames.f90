module model_defnames
! Purpose: Contains routines for alternating between char <-> int names
! Programmers: David McInerney and Dmitri Kavetski (University of Adelaide)
USE nrtype
implicit none
! Structural incompatibility is independent of differentiable implementation status.
integer(I4B), parameter :: soilRejected=-1, soilPending=0, soilActive=1
! Internal properties, not additional user choices or model identifiers.
integer(i4b), parameter :: layoutSingle=1, layoutParallel=2
integer(i4b), parameter :: storageFinite=1, storageReference=2
integer(i4b), parameter :: drainLinear=1, drainPower=2, drainRegularizedPower=3, drainParallel=4, drainHistorical=5
integer(i4b), parameter :: rateLinear=1, rateSpecified=2, rateTopography=3, rateParallel=4
integer(i4b), parameter :: weightAbsent=0, weightQuintic=1, sumComponents=2
! parameterised descriptions
integer(I4B), parameter ::  iopt_additive_e = 1001, &
                            iopt_multiplc_e = 1002, &
                            iopt_tension1_1 = 2001, &
                            iopt_tension2_1 = 2002, &
                            iopt_onestate_1 = 2003, &
                            iopt_tens2pll_2 = 3001, &
                            iopt_unlimfrc_2 = 3002, &
                            iopt_unlimpow_2 = 3003, &
                            iopt_fixedsiz_2 = 3004, &
                            iopt_topmdexp_2 = 3005, &
                            iopt_arno_x_vic = 4001, &
                            iopt_prms_varnt = 4002, &
                            iopt_tmdl_param = 4003, &
                            iopt_perc_f2sat = 5001, &
                            iopt_perc_w2sat = 5002, &
                            iopt_perc_lower = 5003, &
                            iopt_sequential = 6001, &
                            iopt_rootweight = 6002, &
                            iopt_intflwnone = 7001, &
                            iopt_intflwsome = 7002, &
                            iopt_rout_gamma = 8001, &
                            iopt_no_routing = 8002, &
                            iopt_rout_lognm = 8003, &
                            iopt_no_snowmod = 8501, &
                            iopt_temp_index = 8502, &
                            iopt_no_intrcep = 8601, &
                            iopt_gr5h_intrc = 8602, &
                            iopt_topmodel_q = 8701, &
                            iopt_direct_qbs = 8702
! ---
integer(I4B), parameter ::  iopt_TENS1A = 9001, &
                            iopt_TENS1B = 9002, &
                            iopt_TENS_1 = 9003, &
                            iopt_FREE_1 = 9004, &
                            iopt_WATR_1 = 9005, &
                            iopt_TENS_2 = 9006, &
                            iopt_FREE2A = 9007, &
                            iopt_FREE2B = 9008, &
                            iopt_WATR_2 = 9009
! ------------------------------------------
contains
! ------------------------------------------
! These projections also work during setup before the full tuple is valid.
! Keep the historical exponential option outside classifySoil.
pure integer(i4b) function lowerLayout(arch2) result(layout)
  integer(i4b), intent(in) :: arch2
  select case(arch2)
  case(iopt_tens2pll_2)
    layout=layoutParallel
  case(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_fixedsiz_2,iopt_topmdexp_2)
    layout=layoutSingle
  case default
    layout=0
  end select
end function lowerLayout

! Numerical form of the drainage law, independent of the storage layout.
! The linear limit cancels the reference scale exactly. Retain the ordinary
! finite-store power and the regularized groundwater power near zero.
pure integer(i4b) function lowerDrainage(arch2) result(law)
  integer(i4b), intent(in) :: arch2
  select case(arch2)
  case(iopt_tens2pll_2)
    law=drainParallel
  case(iopt_unlimfrc_2)
    law=drainLinear
  case(iopt_fixedsiz_2)
    law=drainPower
  case(iopt_unlimpow_2)
    law=drainRegularizedPower
  case(iopt_topmdexp_2)
    law=drainHistorical
  case default
    law=0
  end select
end function lowerDrainage

! MAXWATR_2 sets a physical limit only for finite storage. The reference
! scale still enters drainage, initialization and diagnostic reconstruction.
pure integer(i4b) function lowerStorageRole(arch2) result(role)
  integer(i4b), intent(in) :: arch2
  select case(arch2)
  case(iopt_tens2pll_2,iopt_fixedsiz_2)
    role=storageFinite
  case(iopt_unlimfrc_2,iopt_unlimpow_2,iopt_topmdexp_2)
    role=storageReference
  case default
    role=0
  end select
end function lowerStorageRole

pure logical function lowerEvaporates(arch1,arch2)
  integer(i4b), intent(in) :: arch1,arch2
  ! Evaporation is limited to two tension stores. Both are upper stores
  ! for tension2_1. A groundwater reference scale supplies no root zone.
  lowerEvaporates=arch1/=iopt_tension2_1.and.lowerStorageRole(arch2)==storageFinite
end function lowerEvaporates

! Resolve a complete soil decision tuple without consulting global SMODL.
! A pending model is structurally valid. Preserve the existing activation
! gates and rejection messages. No new physics is enabled by this translation.
pure subroutine resolveLowerLayer(model,lower,status,reason,partition)
  use model_defn_types, only: UMODEL,lowerLayerOptions,soilPartitionPolicy
  type(UMODEL), intent(in) :: model
  type(lowerLayerOptions), intent(out) :: lower
  integer(i4b), intent(out) :: status
  character(*), optional, intent(out) :: reason
  type(soilPartitionPolicy), optional, intent(out) :: partition

  lower=lowerLayerOptions()
  if(present(partition)) partition=soilPartitionPolicy()
  call classifySoil(model,status,reason)
  if(status==soilRejected) return

  lower%storageRole=lowerStorageRole(model%iARCH2)
  lower%stateLayout=lowerLayout(model%iARCH2)
  lower%drainageLaw=lowerDrainage(model%iARCH2)
  select case(model%iARCH2)
  case(iopt_tens2pll_2)
    lower%referenceRate=rateParallel
  case(iopt_fixedsiz_2)
    lower%referenceRate=rateSpecified
  case(iopt_unlimfrc_2)
    lower%referenceRate=rateLinear
  case(iopt_unlimpow_2)
    lower%referenceRate=merge(rateSpecified,rateTopography,model%iQBSAT==iopt_direct_qbs)
  end select

  ! The evaporation schemes draw from at most two tension stores.
  lower%allowEvaporation=lowerEvaporates(model%iARCH1,model%iARCH2)
  ! Linear drainage can still use a fitted transmissivity exponent for runoff.
  lower%requiresTopoIndex=model%iQSURF==iopt_tmdl_param.or.lower%referenceRate==rateTopography

  ! Target policy only. Keep the current Q_MISSCELL_DIFF weights until PJ2c.6.
  if(.not.present(partition)) return
  ! A full donor must pass on all incoming water even at zero withdrawal.
  ! Internal transfers cancel in the soil balance, but that cancellation
  ! alone cannot keep an individual store within capacity. Use a quintic
  ! for both transfers and system overflow, with distinct destinations.
  if(model%iARCH1==iopt_tension2_1) partition%rchr2excs=weightQuintic
  if(model%iARCH1/=iopt_onestate_1) partition%tens2free_1=weightQuintic
  if(lower%stateLayout==layoutParallel) partition%tens2free_2=weightQuintic

  ! External overflow supplies routing. A quintic goes from exactly zero to
  ! one over the final interval below capacity. Single-store VIC already
  ! directs all effective precipitation to surface runoff at saturation.
  if(model%iARCH1/=iopt_onestate_1.or.model%iQSURF/=iopt_arno_x_vic) partition%oflow_1=weightQuintic
  if(lower%stateLayout==layoutParallel)then
    partition%oflow_2a=weightQuintic
    partition%oflow_2b=weightQuintic
    partition%oflow_2=sumComponents
  else if(lower%storageRole==storageFinite)then
    partition%oflow_2=weightQuintic
  endif
end subroutine resolveLowerLayer

pure logical function sac_percolation_compatible(arch2) result(compatible)
! SAC lower-zone demand requires a finite physical storage capacity.
! MAXWATR_2 is only a reference scale for unlimited groundwater.
integer(I4B), intent(in) :: arch2
compatible = lowerStorageRole(arch2)==storageFinite
end function sac_percolation_compatible

! Called before state assignment by the driver and before soil derivative requests.
! Keep the historical model enumeration unchanged, including invalid SAC pairs.
pure subroutine classifySoil(model,status,reason)
  use model_defn_types, only: UMODEL
  type(UMODEL), intent(in) :: model
  integer(I4B), intent(out) :: status
  character(*), optional, intent(out) :: reason

  status=soilRejected
  if(present(reason)) reason='unknown soil decision'
  if(.not.any(model%iARCH1==[iopt_onestate_1,iopt_tension1_1,iopt_tension2_1])) return
  if(.not.any(model%iARCH2==[iopt_unlimpow_2,iopt_unlimfrc_2,iopt_fixedsiz_2,iopt_tens2pll_2])) return
  if(.not.any(model%iQSURF==[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param])) return
  if(.not.any(model%iQPERC==[iopt_perc_w2sat,iopt_perc_f2sat,iopt_perc_lower])) return
  if(.not.any(model%iESOIL==[iopt_sequential,iopt_rootweight])) return
  if(.not.any(model%iQINTF==[iopt_intflwnone,iopt_intflwsome])) return
  if(.not.any(model%iQBSAT==[iopt_direct_qbs,iopt_topmodel_q])) return
  if(model%iQBSAT==iopt_direct_qbs.and.model%iARCH2/=iopt_unlimpow_2)then
    if(present(reason)) reason='direct_qbs requires unlimpow_2'
    return
  endif
  ! Evaporation draws from at most two tension stores. With both in the upper
  ! layer EVAP_2 is zero, so a third tension store could fill but never dry.
  if(model%iARCH1==iopt_tension2_1.and.model%iARCH2==iopt_tens2pll_2)then
    if(present(reason)) reason='evaporation supports at most two tension stores'
    return
  endif
  if(model%iARCH1/=iopt_onestate_1.and.model%iQPERC==iopt_perc_w2sat)then
    if(present(reason)) reason='perc_w2sat requires onestate_1'
    return
  endif
  if(model%iQPERC==iopt_perc_lower.and..not.sac_percolation_compatible(model%iARCH2))then
    if(present(reason)) reason='perc_lower requires finite groundwater storage'
    return
  endif

  status=soilPending
  if(model%iARCH1/=iopt_onestate_1.or.model%iARCH2/=iopt_unlimpow_2)then
    if(present(reason)) reason='differentiable physics requires onestate_1 and unlimpow_2'
  else if(model%iQPERC/=iopt_perc_w2sat)then
    if(present(reason)) reason='differentiable physics requires perc_w2sat'
  else if(model%iESOIL/=iopt_sequential.or.model%iQINTF/=iopt_intflwnone)then
    if(present(reason)) reason='differentiable physics requires sequential and intflwnone'
  else
    status=soilActive
    if(present(reason)) reason=''
  endif
end subroutine classifySoil
! ------------------------------------------
elemental function desc_str2int(name)result(res)
! Purpose: Converts a string description into its corresponding integer value.
implicit none
! dummies
character(*), intent(in) :: name
integer(I4B) :: res
! Start procedure here
selectcase(name)
case("additive_e"); res = iopt_additive_e
case("multiplc_e"); res = iopt_multiplc_e
case("tension1_1"); res = iopt_tension1_1
case("tension2_1"); res = iopt_tension2_1
case("onestate_1"); res = iopt_onestate_1
case("tens2pll_2"); res = iopt_tens2pll_2
case("unlimfrc_2"); res = iopt_unlimfrc_2
case("unlimpow_2"); res = iopt_unlimpow_2
case("fixedsiz_2"); res = iopt_fixedsiz_2
case("arno_x_vic"); res = iopt_arno_x_vic
case("prms_varnt"); res = iopt_prms_varnt
case("tmdl_param"); res = iopt_tmdl_param
case("perc_f2sat"); res = iopt_perc_f2sat
case("perc_w2sat"); res = iopt_perc_w2sat
case("perc_lower"); res = iopt_perc_lower
case("sequential"); res = iopt_sequential
case("rootweight"); res = iopt_rootweight
case("intflwnone"); res = iopt_intflwnone
case("intflwsome"); res = iopt_intflwsome
case("rout_gamma"); res = iopt_rout_gamma
case("rout_lognm"); res = iopt_rout_lognm
case("no_routing"); res = iopt_no_routing
case("no_snowmod"); res = iopt_no_snowmod
case("temp_index"); res = iopt_temp_index
case("no_intrcep"); res = iopt_no_intrcep
case("gr5h_intrc"); res = iopt_gr5h_intrc
case("topmodel_q"); res = iopt_topmodel_q
case("direct_qbs"); res = iopt_direct_qbs
case("TENS1A");  res = iopt_TENS1A
case("TENS1B");  res = iopt_TENS1B
case("TENS_1");  res = iopt_TENS_1
case("FREE_1");  res = iopt_FREE_1
case("WATR_1");  res = iopt_WATR_1
case("TENS_2");  res = iopt_TENS_2
case("FREE2A");  res = iopt_FREE2A
case("FREE2B");  res = iopt_FREE2B
case("WATR_2");  res = iopt_WATR_2
case default;    res = -999
endselect
! End procedure here
endfunction desc_str2int
! ------------------------------------------
elemental function desc_int2str(intVal)result(res)
! Purpose: Converts an integer description into corresponding string value
implicit none
! dummies
integer(I4B), intent(in) :: intVal
character(10) :: res
! Start procedure here
selectcase(intVal)
case(iopt_TENS1A); res = "TENS1A"
case(iopt_TENS1B); res = "TENS1B"
case(iopt_TENS_1); res = "TENS_1"
case(iopt_FREE_1); res = "FREE_1"
case(iopt_WATR_1); res = "WATR_1"
case(iopt_TENS_2); res = "TENS_2"
case(iopt_FREE2A); res = "FREE2A"
case(iopt_FREE2B); res = "FREE2B"
case(iopt_WATR_2); res = "WATR_2"
case(iopt_additive_e); res = "additive_e"
case(iopt_multiplc_e); res = "multiplc_e"
case(iopt_tension1_1); res = "tension1_1"
case(iopt_tension2_1); res = "tension2_1"
case(iopt_onestate_1); res = "onestate_1"
case(iopt_tens2pll_2); res = "tens2pll_2"
case(iopt_unlimfrc_2); res = "unlimfrc_2"
case(iopt_unlimpow_2); res = "unlimpow_2"
case(iopt_fixedsiz_2); res = "fixedsiz_2"
case(iopt_arno_x_vic); res = "arno_x_vic"
case(iopt_prms_varnt); res = "prms_varnt"
case(iopt_tmdl_param); res = "tmdl_param"
case(iopt_perc_f2sat); res = "perc_f2sat"
case(iopt_perc_w2sat); res = "perc_w2sat"
case(iopt_perc_lower); res = "perc_lower"
case(iopt_sequential); res = "sequential"
case(iopt_rootweight); res = "rootweight"
case(iopt_intflwnone); res = "intflwnone"
case(iopt_intflwsome); res = "intflwsome"
case(iopt_rout_gamma); res = "rout_gamma"
case(iopt_rout_lognm); res = "rout_lognm"
case(iopt_no_routing); res = "no_routing"
case(iopt_no_snowmod); res = "no_snowmod"
case(iopt_temp_index); res = "temp_index"
case(iopt_no_intrcep); res = "no_intrcep"
case(iopt_gr5h_intrc); res = "gr5h_intrc"
case(iopt_topmodel_q); res = "topmodel_q"
case(iopt_direct_qbs); res = "direct_qbs"
case default;      res = "UNDFND"
endselect
! End procedure here
endfunction desc_int2str
! ------------------------------------------
endmodule model_defnames
