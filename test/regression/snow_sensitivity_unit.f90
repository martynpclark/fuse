! Check the snow trajectory independently of the soil solver.
program snow_sensitivity_unit
  use nrtype
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: smodl
  use model_defnames, only: iopt_temp_index, iopt_no_snowmod, iopt_multiplc_e
  use multibands, only: n_bands
  use fuse_globaldata, only: np => NPAR_SNOW, iPerr, iMbase
  use info_types, only: fuse_info
  use work_types, only: fuse_work
  use alloc_scratch_module, only: initSnowDeriv
  use physics_diff_module, only: physics_diff, updateSnow
  implicit none

  type(fuse_info) :: info
  type(fuse_work) :: work
  integer, parameter :: nb=3, nx=2, nt=3
  integer, parameter :: column(np)=[4,7,3,5,8,6,1]
  real(wp), parameter :: dt=.5_wp, area(nb)=[.25_wp,.5_wp,.25_wp]
  real(wp), parameter :: base(np)=[-.2_wp,5._wp,1._wp,.003_wp,.35_wp,-5._wp,1.2_wp]
  real(wp) :: y(0:nb,nx,nt), plus(0:nb,nx,nt), minus(0:nb,nx,nt)
  real(wp) :: jac(np,0:nb,nx,nt), reverse(np,0:nb,nx,nt), x(np), h
  integer(i4b) :: i, ierr
  character(256) :: message

  smodl%iSnowM=iopt_temp_index
  smodl%iRferr=iopt_multiplc_e
  n_bands=nb
  info%config%physics_mode='differentiable'
  info%space%nx_local=nx
  info%space%ny_local=1
  allocate(info%config%listParam(8),work%adj%df_dPar(8),work%adj%dL_dPar(8))
  info%config%listParam%parname=[character(9) :: &
     'RFERR_MLT','BASERTE','MFMIN','MBASE','PXTEMP','LAPSE','MFMAX','OPG']
  work%adj%dL_dPar=-123._wp
  allocate(work%snow%sbands(nb))
  do i=1,nb
    allocate(work%snow%sbands(i)%var%dSWE_dParam(np))
  enddo
  work%snow%z_forcing=1000._wp
  work%snow%sbands%info%z_mid=[600._wp,1000._wp,1400._wp]
  work%snow%sbands%info%af=area
  work%step%time%iy=2024
  work%step%time%im=3

  ! Repeat the same parameter set with cells visited in the opposite order.
  call trajectory(base,.false.,y,jac)
  call trajectory(base,.true.,plus,reverse)
  if (any(plus/=y).or.any(reverse/=jac)) error stop 'cell order or reset'
  call trajectory(base,.false.,plus)
  if (allocated(work%snow%dSweCell).or.any(plus/=y)) error stop 'forward path changed'

  do i=1,np
    x=base
    h=1.e-6_wp*max(1._wp,abs(x(i)))
    x(i)=base(i)+h
    call trajectory(x,.false.,plus)
    x(i)=base(i)-h
    call trajectory(x,.false.,minus)
    if (.not.all(ieee_is_finite(jac(i,:,:,:)))) error stop 'nonfinite derivative'
    if (.not.all(abs((plus-minus)/(2*h)-jac(i,:,:,:)) <= &
                 1.e-7_wp*max(1._wp,abs(jac(i,:,:,:))))) error stop 'snow finite difference'
  enddo

  call checkFluxRows()
  work%par%param_adjust%rferr_mlt=base(iPerr)

  ! Equinox, zero thermal excess, melt factor 3. Set middle band exactly at the cap.
  call initSnowDeriv(info,work,.true.,ierr,message)
  if (ierr/=0) error stop 'snow setup'
  work%step%time%id=21
  work%step%force%ppt=0._wp
  work%step%force%temp=0._wp
  work%par%param_adjust%mbase=0._wp
  work%snow%sbands%var%swe=dt*3._wp*.005_wp
  work%snow%dSweCell(iPerr,2,1,1)=4._wp
  call updateSnow(work,dt,1,1,ierr,message)
  if (ierr/=0.or.work%snow%sbands(2)%var%dMelt_dSWE/=1._wp/dt) error stop 'melt tie'
  if (any(work%snow%sbands(2)%var%dMelt_dPar/=0._wp)) error stop 'tie partial'
  if (work%snow%dPptTotal(iPerr)/=area(2)*4._wp/dt) error stop 'lost incoming sensitivity'
  if (any(work%snow%dSweCell(:,2,1,1)/=0._wp)) error stop 'tie storage'

  ! A small positive remainder is still energy limited.
  work%snow%sbands(2)%var%swe=dt*3._wp*.005_wp+5.e-13_wp
  call updateSnow(work,dt,1,1,ierr,message)
  if (ierr/=0.or.work%snow%sbands(2)%var%swe<=0._wp) error stop 'tiny SWE'
  if (abs(work%snow%dSweCell(iMbase,2,1,1)-1.5_wp*dt)>1.e-13_wp) error stop 'tiny SWE derivative'

  call checkDepletion()

  info%config%listParam(2)%parname='OPG'
  call initSnowDeriv(info,work,.true.,ierr,message)
  if (ierr==0) error stop 'duplicate parameter'
  info%config%listParam(2)%parname='BASERTE'
  info%config%listParam(8)%parname='MAXWATR_1'
  call initSnowDeriv(info,work,.true.,ierr,message)
  if (ierr==0) error stop 'missing parameter'

  smodl%iSnowM=iopt_no_snowmod
  call initSnowDeriv(info,work,.true.,ierr,message)
  if (ierr/=0) error stop 'no-snow setup'
  work%step%force%ppt=7._wp
  call updateSnow(work,dt,1,1,ierr,message)
  if (ierr/=0.or.work%adj%df_dPar(1)%eff_ppt/=7._wp) error stop 'no-snow derivative'
  if (any(work%adj%df_dPar(2:)%eff_ppt/=0._wp)) error stop 'inactive column'
  if (any(work%adj%dL_dPar/=-123._wp)) error stop 'loss gradient overwritten'
  ! An invalid snow option should identify both routines before reaching the soil solver.
  smodl%iSnowM=-1
  call physics_diff(work,info%config%diff_solver,dt,1,1,1,ierr,message)
  if (ierr/=10.or.index(message,'physics_diff/updateSnow/unknown SMODL%iSNOWM option')/=1) &
    error stop 'snow error trace'
  print *, 'PASS: snow sensitivities'
contains

  ! Compare the four local flux rows with independent perturbations at fixed starting SWE.
  subroutine checkFluxRows()
    real(wp) :: rows(4,np), upper(4), lower(4), par(np), step, dummy(0:nb,nx,nt)
    integer :: k
    call trajectory(base,.false.,dummy,reverse,firstRows=rows)
    do k=1,np
      step=1.e-6_wp*max(1._wp,abs(base(k)))
      par=base
      par(k)=base(k)+step
      call trajectory(par,.false.,dummy,firstFlux=upper)
      par(k)=base(k)-step
      call trajectory(par,.false.,dummy,firstFlux=lower)
      if (.not.all(abs((upper-lower)/(2*step)-rows(:,k))<=1.e-7_wp*max(1._wp,abs(rows(:,k))))) &
        error stop 'snow flux Jacobian'
    enddo
  end subroutine checkFluxRows

  ! A storm supplies half rain and half snow. Dry days melt one mm each.
  subroutine checkDepletion()
    real(wp), parameter :: packs(3)=[100._wp,100.5_wp,100._wp+2._wp**(-41)]
    integer :: k,day
    real(wp) :: total
    work%snow%sbands%info%z_mid=work%snow%z_forcing
    associate(p=>work%par%param_adjust)
      p%mbase=0._wp; p%pxtemp=0._wp; p%mfmin=2._wp; p%mfmax=2._wp
      p%opg=0._wp; p%rferr_mlt=1._wp
    end associate
    do k=1,size(packs)
      call initSnowDeriv(info,work,.true.,ierr,message)
      if (ierr/=0) error stop 'depletion setup'
      work%snow%sbands%var%swe=0._wp
      total=0._wp
      do day=0,101
        work%step%force%temp=merge(0._wp,.49995_wp,day==0)
        work%step%force%ppt=merge(2*packs(k),0._wp,day==0)
        call updateSnow(work,1._wp,1,1,ierr,message)
        if (ierr/=0) error stop 'depletion step'
        if (day==0) cycle
        total=total+work%adj%df_dPar(1)%eff_ppt
        if (day==100.and.k==1.and.total/=packs(k)) error stop 'exact depletion timing'
        if (day==100.and.k>1.and.total/=0._wp) error stop 'early transfer'
      enddo
      if (.not.ieee_is_finite(total).or.abs(total-packs(k))>1.e-10_wp) error stop 'season sensitivity'
    enddo
  end subroutine checkDepletion

  subroutine trajectory(par,backward,values,deriv,firstFlux,firstRows)
    real(wp), intent(in) :: par(np)
    logical, intent(in) :: backward
    real(wp), intent(out) :: values(0:nb,nx,nt)
    real(wp), optional, intent(out) :: deriv(np,0:nb,nx,nt)
    real(wp), optional, intent(out) :: firstFlux(4),firstRows(4,np)
    real(wp), parameter :: temp(nt)=[0._wp,1.2_wp,4._wp], ppt(nt)=[8._wp,2._wp,1._wp]
    real(wp) :: swe(nb,nx), previous(np,nb), dLiquid(np), dInput(np)
    integer :: j,k,cell,band

    call initSnowDeriv(info,work,present(deriv),ierr,message)
    if (ierr/=0) error stop 'trajectory setup'
    if (present(deriv)) then
      if (any(work%snow%parIndex/=column)) error stop 'parameter order'
      if (any(work%snow%dSweCell/=0._wp)) error stop 'initial sensitivities'
    endif
    associate(p=>work%par%param_adjust)
      p%mbase=par(1); p%mfmax=par(2); p%mfmin=par(3); p%pxtemp=par(4)
      p%opg=par(5); p%lapse=par(6); p%rferr_mlt=par(7)
    end associate
    swe(:,1)=[.8_wp,10._wp,5._wp]
    swe(:,2)=0._wp
    do j=1,nt
      work%step%time%id=20+j
      do k=1,nx
        cell=merge(nx+1-k,k,backward)
        work%step%force%temp=temp(j)+real(cell-1,wp)
        ! Put the upper band near the phase threshold with nonzero elevation contrast.
        if (present(firstFlux).or.present(firstRows)) work%step%force%temp=2._wp
        work%step%force%ppt=ppt(j)*cell
        work%snow%sbands%var%swe=swe(:,cell)
        if (present(deriv)) previous=work%snow%dSweCell(:,:,cell,1)
        call updateSnow(work,dt,cell,1,ierr,message)
        if (ierr/=0) error stop 'snow step'
        if (cell==1.and.j==1) then
          associate(b=>work%snow%sbands(3)%var)
            if (present(firstFlux)) firstFlux=[b%snowaccmltn, work%step%force%ppt*par(7)*(1+.4_wp*par(5))-b%snowaccmltn, &
                                               b%snowmelt,b%snowmelt]
            ! In the upper band the first interval has ample snow, so actual = potential.
            if (present(firstRows)) then
              firstRows(1,:)=b%dSnow_dPar
              firstRows(2,:)=b%dRain_dPar
              firstRows(3,:)=b%dPotMelt_dPar
              firstRows(4,:)=b%dMelt_dPar
            endif
          end associate
        endif
        swe(:,cell)=work%snow%sbands%var%swe
        values(0,cell,j)=work%step%flux%eff_ppt
        values(1:,cell,j)=swe(:,cell)
        if (.not.present(deriv)) cycle
        deriv(:,0,cell,j)=work%adj%df_dPar(column)%eff_ppt
        deriv(:,1:,cell,j)=work%snow%dSweCell(:,:,cell,1)
        if (work%adj%df_dPar(2)%eff_ppt/=0._wp) error stop 'soil column'
        dLiquid=work%snow%dPptDirect
        do band=1,nb
          associate(b=>work%snow%sbands(band)%var)
            if (abs(b%dRain_dPar(4)+b%dSnow_dPar(4))>1.e-12_wp) error stop 'phase partition'
            if (b%dMelt_dSWE==0._wp) then
              if (any(b%dMelt_dPar/=b%dPotMelt_dPar)) error stop 'potential melt'
            else
              if (b%dMelt_dSWE/=1/dt.or.any(b%dMelt_dPar/=0._wp)) error stop 'storage limit'
            endif
          end associate
          dLiquid=dLiquid+area(band)*work%snow%sbands(band)%var%dMelt_dSWE*previous(:,band)
        enddo
        if (maxval(abs(dLiquid-deriv(:,0,cell,j)))>1.e-10_wp) error stop 'snow chain rule'

        ! Differentiate area-weighted band precipitation for the fixed geometry above.
        dInput=0._wp
        dInput(7)=work%step%force%ppt*(.5_wp+.25_wp*(1+.4_wp*par(5)+1/(1+.4_wp*par(5))))
        dInput(5)=work%step%force%ppt*par(7)*.1_wp*(1-1/(1+.4_wp*par(5))**2)
        if (maxval(abs(dLiquid+matmul(deriv(:,1:,cell,j)-previous,area)/dt-dInput))>1.e-10_wp) &
          error stop 'snow sensitivity balance'
      enddo
    enddo
  end subroutine trajectory
end program snow_sensitivity_unit
