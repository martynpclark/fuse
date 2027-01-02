! Distinguish physical capacity, reference storage and the solver guard.
program soil_lower_limits_unit
  use nrtype, only: wp,i4b,lgt
  use model_defn, only: SMODL,CSTATE,NSTATE
  use model_defnames
  use work_types, only: fuse_work
  use assign_stt_module, only: assign_stt
  use xtry_2_str_module, only: XTRY_2_STR
  use overshoot_module, only: get_bounds
  use evap_lower_diff_module, only: evap_lower_diff
  use q_misscell_diff_module, only: q_misscell_diff
  use conserve_clamp_module, only: conserve_clamp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(fuse_work) :: cell(2)
  integer(i4b), parameter :: arch(*)=[iopt_fixedsiz_2,iopt_unlimfrc_2,iopt_unlimpow_2,iopt_tens2pll_2]
  integer(i4b), parameter :: upper(*)=[iopt_onestate_1,iopt_tension1_1,iopt_tension2_1]
  integer :: a,b,j,n
  real(wp), parameter :: scales(*)=[128._wp,512._wp]
  n=0
  SMODL%iQSURF=iopt_arno_x_vic
  SMODL%iESOIL=iopt_sequential
  do j=1,2
    associate(p=>cell(j)%par%param_adjust,d=>cell(j)%par%param_derive)
      p%MAXWATR_1=64
      p%MAXWATR_2=scales(j)
      p%PERCFRAC=.25_wp
      d%MAXTENS_1=32
      d%MAXTENS_1A=16
      d%MAXTENS_1B=16
      d%MAXFREE_1=32
      d%MAXTENS_2=scales(j)/2
      d%MAXFREE_2A=scales(j)/8
      d%MAXFREE_2B=3*scales(j)/8
    end associate
  enddo
  do a=1,size(arch)
    SMODL%iARCH2=arch(a)
    if(sac_percolation_compatible(arch(a)).neqv.(a==1.or.a==4)) error stop 'SAC eligibility'
    do b=1,size(upper)
      if(a==4.and.b==3) cycle ! evaporation is limited to two tension stores
      SMODL%iARCH1=upper(b)
      call assign_stt()
      do j=1,3
        call check(cell(mod(j-1,2)+1),scales(mod(j-1,2)+1))
        n=n+1
      enddo
    enddo
  enddo
  if(n/=33) error stop 'lower limits coverage'
  print *, 'soil_lower_limits_unit PASS configurations=',n
contains
  subroutine check(w,m)
    type(fuse_work), intent(inout) :: w
    real(wp), intent(in) :: m
    real(wp), parameter :: fill(*)=[0._wp,.25_wp,.75_wp,.975_wp,1._wp,1.5_wp]
    real(wp) :: lo(NSTATE),hi(NSTATE),x(NSTATE),f,expected,pet,overflow
    integer :: k,t
    logical(lgt) :: changed
    logical :: finite,parallel
    parallel=SMODL%iARCH2==iopt_tens2pll_2
    finite=parallel.or.SMODL%iARCH2==iopt_fixedsiz_2
    call get_bounds(w,lo,hi)
    if(any(lo/=0)) error stop 'dry bound'
    if(parallel)then
      if(any(hi(NSTATE-2:)/=[m/2,m/8,3*m/8])) error stop 'parallel capacities'
    else
      if(hi(NSTATE)/=merge(m,1000*m,finite)) error stop 'physical limit or guard'
    endif
    associate(q=>w%step%flux,s=>w%step%state1,start=>w%step%state0)
      q%QSURF=0
      q%EFF_PPT=0
      q%QPERC_12=8
      do k=1,size(fill)
        f=fill(k)
        if(f>1.and.finite) cycle
        x=0
        if(parallel)then
          x(NSTATE-2:)=f*hi(NSTATE-2:)
        else
          x(NSTATE)=f*m
        endif
        call XTRY_2_STR(x,s,w%par%param_derive)
        call near(s%WATR_2,f*m)
        call near(s%TENS_2,merge(f*m/2,min(f*m,m/2),parallel))
        do t=0,1
          pet=4*t
          w%step%force%PET=pet
          q%EVAP_1=pet/4
          q%EVAP_2=-1
          call evap_lower_diff(w)
          expected=0
          if(finite.and.SMODL%iARCH1/=iopt_tension2_1) expected=.75_wp*pet*merge(f,min(2*f,1._wp),parallel)
          call near(q%EVAP_2,expected)
        enddo
        q%OFLOW_2=-1
        q%OFLOW_2A=-1
        q%OFLOW_2B=-1
        q%TENS2FREE_2=-1
        call q_misscell_diff(w)
        if(parallel)then
          call near(q%OFLOW_2,q%OFLOW_2A+q%OFLOW_2B)
        else
          if(any([q%OFLOW_2A,q%OFLOW_2B,q%TENS2FREE_2]/=0)) error stop 'inactive components'
          overflow=0
          ! Independent baseline for the existing finite single-store weight.
          if(finite) overflow=8/(1+exp(15._wp-20*f))
          call near(q%OFLOW_2,overflow)
        endif
      enddo

      ! Deplete either WATR_1 or FREE_1. Correcting 8 to 6 mm/day over
      ! half a day leaves 3 mm for a lower store with 1 mm of headroom.
      if(SMODL%iARCH1==iopt_tension2_1) return
      x=0
      call XTRY_2_STR(x,s,w%par%param_derive)
      start=s
      q%EVAP_1=0
      q%EVAP_2=0
      q%QINTF_1=0
      q%QBASE_2=0
      q%QBASE_2A=0
      q%QBASE_2B=0
      if(SMODL%iARCH1==iopt_onestate_1)then
        start%WATR_1=3
        s%WATR_1=-1
      else
        start%FREE_1=3
        s%FREE_1=-1
      endif
      if(parallel)then
        start%TENS_2=m/2
        start%FREE_2A=m/8-1
        start%FREE_2B=3*m/8
      else
        start%WATR_2=m-1
      endif
      call conserve_clamp(w,.5_wp,changed)
      if(.not.changed) error stop 'missing upper correction'
      call near(q%QPERC_12,6._wp)
      call near(q%OFLOW_2,merge(4._wp,0._wp,finite))
      if(parallel)then
        call near(s%TENS_2+s%FREE_2A+s%FREE_2B,m)
        call near(q%OFLOW_2A,1._wp)
        call near(q%OFLOW_2B,3._wp)
      else
        call near(s%WATR_2,m-1+.5_wp*(6-q%OFLOW_2))
        ! Direct lower overshoot with no upstream correction.
        s%WATR_2=m+2
        q%OFLOW_2=0
        call conserve_clamp(w,.5_wp,changed)
        if(changed.neqv.finite) error stop 'lower overshoot flag'
        call near(s%WATR_2,merge(m,m+2,finite))
        call near(q%OFLOW_2,merge(4._wp,0._wp,finite))
      endif
    end associate
  end subroutine check

  subroutine near(value,target)
    real(wp), intent(in) :: value,target
    if(.not.ieee_is_finite(value).or.abs(value-target)>1.e-12_wp)then
      print *, 'lower, upper, cell, actual, expected',a,b,j,value,target
      error stop 'lower limits comparison'
    endif
  end subroutine near
end program soil_lower_limits_unit
