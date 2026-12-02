! Local monochromatic AOD adapter, NOT a satellite spectral-response coefficient.
! CRTM 2.3 AOD FWD/K reads SC%Wavenumber in CRTM_AerosolScatter; it does not
! use the gas TauCoeff or radiance/surface calculation. Never use for radiances.
module grid_aod_spectral
  use CRTM_SpcCoeff, only: SC
  use CRTM_AerosolCoeff, only: AeroC
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: begin_aod_550, end_aod_550
contains
  subroutine begin_aod_550(sensor, saved)
    integer, intent(in) :: sensor
    real(8), intent(out) :: saved(2)
    real(8), parameter :: wn=1.d7/550.d0
    if (.not.allocated(SC)) error stop 'Spectral adapter requires initialized CRTM'
    if (sensor<1.or.sensor>size(SC)) error stop 'Invalid spectral sensor index'
    if (SC(sensor)%n_Channels/=20) error stop 'Unexpected spectral carrier dimensions'
    if (trim(SC(sensor)%Sensor_Id)/='v.modis_terra') error stop 'Unexpected spectral carrier'
    if (.not.ieee_is_finite(SC(sensor)%Wavenumber(4))) error stop 'Invalid carrier wavenumber'
    if (abs(1.d7/SC(sensor)%Wavenumber(4)-553.32873922120928d0)>1.d-7) &
      error stop 'Carrier already changed or unsupported'
    if (wn<minval(AeroC%Frequency).or.wn>maxval(AeroC%Frequency)) &
      error stop '550 nm outside aerosol optical table'
    saved=[SC(sensor)%Wavenumber(4),SC(sensor)%Frequency(4)]
    SC(sensor)%Wavenumber(4)=wn
    SC(sensor)%Frequency(4)=wn*29.9792458d0 ! cm^-1 to GHz, diagnostics consistency.
  end subroutine
  subroutine end_aod_550(sensor, saved)
    integer, intent(in) :: sensor
    real(8), intent(in) :: saved(2)
    SC(sensor)%Wavenumber(4)=saved(1)
    SC(sensor)%Frequency(4)=saved(2)
  end subroutine
end module
