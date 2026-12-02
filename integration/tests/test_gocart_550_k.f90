! Exercise the UNMODIFIED DTC Set_CRTM_Aerosol_ forward mapper and CRTM.
! Positive synthetic profiles only: not an atmospheric/scientific experiment.
program test_gocart_550_k
  use CRTM_Module
  use CRTM_AOD_Module, only: CRTM_AOD, CRTM_AOD_K
  use constants, only: init_constants_derived
  use CRTM_SpcCoeff, only: SC
  use grid_aod_spectral, only: begin_aod_550, end_aod_550
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(CRTM_ChannelInfo_type) :: channels(1)
  type(CRTM_Atmosphere_type) :: atmos(1), ak(20,1)
  type(CRTM_RTSolution_type) :: rt(20,1), rk(20,1)
  character(1024) :: directory
  character(13) :: sensors(1) = [character(13) :: 'v.modis_terra']
  character(20) :: names(15)=[character(20)::'sulf','bc1','bc2','oc1','oc2', &
       'dust1','dust2','dust3','dust4','dust5','seas1','seas2','seas3','seas4','p25']
  integer :: status, k, i, species, irh, ieps
  real(8) :: plus, minus, analytic, numerical, relative, maxrel, step
  real(8) :: original(4,15), work(4,15), rh(4), jac(4,15), direction(4,15)
  real(8) :: saved(2), native(20), changed(20), restored(20), native_wn(20), native_freq(20)
  real(8), parameter :: mass=1.d-5, steps(3)=[1.d-7,1.d-8,1.d-9]
  external Set_CRTM_Aerosol_

  call init_constants_derived
  call get_command_argument(1,directory)
  if(len_trim(directory)==0) error stop 'Need coefficient directory'
  status=CRTM_Init(sensors,channels,File_Path=trim(directory)//'/', &
                  Load_CloudCoeff=.false.,Load_AerosolCoeff=.true.,Quiet=.true.)
  if(status/=0) error stop 'CRTM Init failed'
  call CRTM_Atmosphere_Create(atmos,4,2,0,14)
  atmos(1)%level_pressure=[1.d0,250.d0,500.d0,750.d0,1000.d0]
  atmos(1)%pressure=[125.d0,375.d0,625.d0,875.d0]
  atmos(1)%temperature=280.d0
  atmos(1)%absorber_id=[H2O_ID,O3_ID]
  atmos(1)%absorber_units=[MASS_MIXING_RATIO_UNITS,VOLUME_MIXING_RATIO_UNITS]
  atmos(1)%absorber(:,1)=1.d0
  atmos(1)%absorber(:,2)=.03d0
  call CRTM_RTSolution_Create(rt,4)
  call CRTM_RTSolution_Create(rk,4)
  original=mass
  rh=.4d0
  native_wn=SC(1)%Wavenumber
  native_freq=SC(1)%Frequency
  work=original
  call forward(work,plus)
  do i=1,20
    native(i)=sum(rt(i,1)%layer_optical_depth)
  enddo
  call begin_aod_550(1,saved)
  if(abs(1.d7/SC(1)%Wavenumber(4)-550.d0)>1.d-10) error stop 'Not exactly 550 nm'
  work=original
  call forward(work,plus)
  do i=1,20
    changed(i)=sum(rt(i,1)%layer_optical_depth)
    if(i/=4.and.changed(i)/=native(i)) error stop 'Unrelated optical channel changed'
  enddo
  if(abs(changed(4)-native(4))<1.d-12) error stop 'Wavelength did not affect AOD'
  print *, 'NATIVE_553_VS_550_AOD=',native(4),changed(4)
  do i=1,20
     ak(i,1)=atmos(1)
  enddo
  maxrel=0.d0
  do irh=1,3
     rh=.2d0*irh
     work=original
     call Set_CRTM_Aerosol_(4,15,14,names,work,rh,atmos(1)%aerosol)
     call CRTM_Atmosphere_Zero(ak)
     do i=1,20
        rk(i,1)%layer_optical_depth=1.d0
     enddo
     status=CRTM_AOD_K(atmos,rk,channels,rt,ak)
     if(status/=0) error stop 'Unit-seed K failed'
     do species=1,14
        jac(:,species)=ak(4,1)%aerosol(species)%concentration
     enddo
     jac(:,15)=.78d0*jac(:,6)+.22d0*jac(:,7)
     do species=1,15
        do k=1,4
           analytic=jac(k,species)
           do ieps=1,3
              step=steps(ieps)
              work=original
              work(k,species)=work(k,species)+step
              call forward(work,plus)
              work=original
              work(k,species)=work(k,species)-step
              call forward(work,minus)
              numerical=(plus-minus)/(2.d0*step)
              relative=abs(analytic-numerical)/max(abs(numerical),1.d-20)
              maxrel=max(maxrel,relative)
              if(.not.ieee_is_finite(relative).or.relative>1.d-7.or.analytic<=0.d0) &
                 error stop 'GOCART individual derivative failed'
           enddo
        enddo
     enddo
     ! Mixed-species directional check, including P25.
     do species=1,15
        do k=1,4
           direction(k,species)=sin(real(4*species+k,8))
        enddo
     enddo
     analytic=sum(jac*direction)
     work=original+steps(2)*direction
     call forward(work,plus)
     work=original-steps(2)*direction
     call forward(work,minus)
     numerical=(plus-minus)/(2.d0*steps(2))
     relative=abs(analytic-numerical)/max(abs(numerical),1.d-20)
     maxrel=max(maxrel,relative)
     if(.not.ieee_is_finite(relative).or.relative>1.d-7) error stop 'Directional derivative failed'
     print *, 'RH_P25_JAC_DIRECTIONAL_RELERR=',rh(1),jac(1,15),relative
  enddo
  print *, 'MAX_RELERR=',maxrel
  call end_aod_550(1,saved)
  if(any(SC(1)%Wavenumber/=native_wn).or.any(SC(1)%Frequency/=native_freq)) &
    error stop 'Original spectral metadata not restored'
  rh=.4d0
  work=original
  call forward(work,plus)
  do i=1,20
    restored(i)=sum(rt(i,1)%layer_optical_depth)
  enddo
  if(any(restored/=native)) error stop 'Original optical result not restored'
  ! Quantify the spectral difference for each pure GOCART control species/RH.
  do irh=1,3
    rh=.2d0*irh
    do species=1,15
      work=0.d0
      work(:,species)=mass
      call forward(work,minus)
      call begin_aod_550(1,saved)
      ! Set_CRTM_Aerosol_ can modify its input: reset before each evaluation.
      work=0.d0
      work(:,species)=mass
      call forward(work,plus)
      call end_aod_550(1,saved)
      if(.not.ieee_is_finite(plus).or.plus<=0.d0) error stop 'Invalid pure species AOD'
      print *, 'PURE_SPECIES_RH_NATIVE_550_RATIO=',species,rh(1),minus,plus,plus/minus
    enddo
  enddo
  status=CRTM_Destroy(channels)
  if(status/=0) error stop 'Destroy failed'
  print *, 'GOCART_550_15_SPECIES_FINITE_DIFFERENCE_AND_RESTORE_PASS'
contains
  subroutine forward(concentrations,aod)
    real(8),intent(inout):: concentrations(4,15)
    real(8),intent(out):: aod
    call Set_CRTM_Aerosol_(4,15,14,names,concentrations,rh,atmos(1)%aerosol)
    status=CRTM_AOD(atmos,channels,rt)
    if(status/=0) error stop 'Forward failed'
    aod=sum(rt(4,1)%layer_optical_depth)
  end subroutine
end program
