MODULE model_defn_types

 ! ---------------------------------------------------------------------------------------
 ! Creator:
 ! --------
 ! Martyn Clark
 ! Modified by Brian Henn to include snow model, 6/2013
 ! Modified by Martyn Clark to separate data tyoes from data store, 01/2026
 ! Modified by Cyril Thebault to include interception, 7/2026
 ! ---------------------------------------------------------------------------------------
 
 USE nrtype
 
 implicit none
 private

 public :: DESC, UMODEL, SNAMES, FNAMES

 ! Resolved decisions only. Keep UMODEL and the external decision codes intact.
 public :: lowerLayerOptions, soilPartitionPolicy

 type lowerLayerOptions
   integer(i4b) :: stateLayout=0, storageRole=0
   integer(i4b) :: drainageLaw=0, referenceRate=0
   logical :: allowEvaporation=.false., requiresTopoIndex=.false.
 end type lowerLayerOptions

 ! Intended differentiable weights for PJ2c.6, separate from the state layout.
 ! Zero denotes an absent flux. No storage, parameters or mutable cache here.
 type soilPartitionPolicy
   integer(i4b) :: rchr2excs=0, tens2free_1=0, tens2free_2=0
   integer(i4b) :: oflow_1=0, oflow_2=0, oflow_2a=0, oflow_2b=0
 end type soilPartitionPolicy

 ! description of model component
 TYPE DESC
  CHARACTER(LEN=16)                    :: MCOMPONENT      ! description of model component
 END TYPE DESC
 
 ! structure that holds (x) unique combinations
 TYPE UMODEL
  INTEGER(I4B)                         :: MODIX           ! model index
  CHARACTER(LEN=256)                   :: MNAME           ! model name
  INTEGER(I4B)                         :: iRFERR
  INTEGER(I4B)                         :: iARCH1
  INTEGER(I4B)                         :: iARCH2
  INTEGER(I4B)                         :: iQSURF
  INTEGER(I4B)                         :: iQPERC
  INTEGER(I4B)                         :: iESOIL
  INTEGER(I4B)                         :: iQINTF
  INTEGER(I4B)                         :: iQ_TDH
  INTEGER(I4B)                         :: iSNOWM           ! snow
  INTEGER(I4B)                         :: iINTRC           ! interception
  INTEGER(I4B)                         :: iQBSAT = 0       ! reference baseflow
 END TYPE UMODEL

 ! structure to hold model state names
 TYPE SNAMES
  INTEGER(I4B)                         :: iSNAME          ! integer value of state name
 END TYPE SNAMES
 
 ! structure to hold model flux names
 TYPE FNAMES
  CHARACTER(LEN=16)                    :: FNAME           ! state name
 END TYPE FNAMES

END MODULE model_defn_types
