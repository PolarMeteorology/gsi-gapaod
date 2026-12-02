! GSI-GapAOD prototype: explicit real schema 3 and synthetic schema 2.
! Original research integration: Yigitalp Kara (2026); see repository license.
! Unified supported source identities; no arbitrary sensor/product support.
! Daily composite representative time is an approximation, not an instantaneous measurement.
! One product per file/experiment. Source IDs below are LOCAL, not WMO IDs.
subroutine read_grid_aod(nread,ndata,nodata,product,infile,gstime,lunout, &
                        obstype,twind,sis,ithin,mype_root,mype_sub,npe_sub,nobs)
  use kinds, only: r_kind,i_kind
  use netcdf
  use gridmod, only: regional,tll2xy
  use constants, only: deg2rad,r60inv
  use gsi_4dvar, only: l4dvar,l4densvar,iwinbgn
  use mpimod, only: npe
  use obsmod, only: rmiss_single
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
  implicit none
  integer(i_kind),intent(inout):: nread,ndata,nodata,nobs(npe)
  integer(i_kind),intent(in):: lunout,ithin,mype_root,mype_sub,npe_sub
  character(*),intent(in):: product,infile,obstype
  character(20),intent(in):: sis
  real(r_kind),intent(in):: gstime,twind
  integer:: nc,dim,n,i,k,v,version,synthetic,source_id,nmind,year,month,day,pilot,status
  integer:: idate5(5),days(12),q_reject,t_reject,space_reject,value_reject
  integer,allocatable:: dates(:),qc(:)
  real(r_kind),allocatable:: lat(:),lon(:),aod(:),sigma(:),seconds(:),out(:,:)
  real(r_kind):: wave,x,y,lon360,tdiff,t4dv
  logical:: outside
  character(64):: source,representation,error_model,spatial
  integer,parameter:: nreal=13,nchan=20,ilat=4,ilon=3

  nread=0; ndata=0; nodata=0
  if (.not.regional.or.l4dvar.or.l4densvar) error stop 'grid_aod v1 requires regional 3DVar'
  if (ithin/=0.or.npe_sub/=1) error stop 'grid_aod v1 requires unthinned single-reader input'
  if (mype_sub/=mype_root) return
  if (trim(sis)/='v.modis_terra') error stop 'grid_aod v1 explicit CRTM band mismatch'
  select case(trim(product))
  case('cams'); source_id=201
  case('maiac'); source_id=202
  case('cf_rf_oi'); source_id=203
  case default; error stop 'Unsupported grid_aod source identity'
  end select
  call ck(nf90_open(trim(infile),nf90_nowrite,nc))
  call ck(nf90_get_att(nc,nf90_global,'schema_version',version))
  call ck(nf90_get_att(nc,nf90_global,'synthetic_test',synthetic))
  call ck(nf90_get_att(nc,nf90_global,'source_product',source))
  call ck(nf90_get_att(nc,nf90_global,'time_representation',representation))
  call ck(nf90_get_att(nc,nf90_global,'error_model',error_model))
  call ck(nf90_get_att(nc,nf90_global,'spatial_handling',spatial))
  call ck(nf90_get_att(nc,nf90_global,'wavelength_nm',wave))
  select case(version)
  case(2)
    if(synthetic/=1) error stop 'Schema 2 requires explicit synthetic data'
    status=nf90_get_att(nc,nf90_global,'exploratory_real_data_pilot',pilot)
    if(status==nf90_noerr) then
      if(pilot/=0) error stop 'Synthetic schema cannot claim real-data pilot status'
    else if(status/=nf90_enotatt) then
      call ck(status)
    endif
    if(trim(representation)/='instantaneous_utc') error stop 'Synthetic fixtures require exact UTC time'
    if(trim(error_model)/='synthetic_known_sigma') error stop 'Unrecognized synthetic uncertainty policy'
    if(trim(spatial)/='independent_synthetic_points') error stop 'Synthetic fixtures require explicit sampling policy'
    write(6,*) 'SYNTHETIC_INTERFACE_TEST_ONLY: NOT scientific product observations'
  case(3)
    call ck(nf90_get_att(nc,nf90_global,'exploratory_real_data_pilot',pilot))
    if(synthetic/=0.or.pilot/=1) error stop 'Requires explicit real-data pilot schema 3'
    if(trim(source)=='cams') then
      if(trim(representation)/='instantaneous_utc') error stop 'CAMS must have verified valid time'
    else
      if(trim(representation)/='daily_composite_representative_12utc') &
        error stop 'Daily composite requires explicit approximation'
    endif
    if(trim(error_model)/='non2012_calibrated_candidate_diagonal_R') &
      error stop 'Unrecognized pilot uncertainty policy'
    if(trim(spatial)/='full_native_land_sea_no_thinning') error stop 'Requires full-native experimental policy'
    write(6,*) 'FULL_NATIVE_SUPPORTED_GRID: no thinning; correlated diagonal R and ocean/gap sigma UNVALIDATED'
    write(6,*) 'EXPLORATORY_REAL_DATA_PILOT: provisional B/R and composite representative-time approximation'
  case default
    error stop 'Unsupported grid_aod schema: expected synthetic 2 or real 3'
  end select
  if(trim(source)/=trim(product)) error stop 'grid_aod product identity mismatch'
  if(.not.ieee_is_finite(wave)) error stop 'Nonfinite wavelength'
  if(abs(wave-550._r_kind)>1.e-6_r_kind) error stop 'Only monochromatic 550 nm supported'
  call ck(nf90_inq_dimid(nc,'observation',dim))
  call ck(nf90_inquire_dimension(nc,dim,len=n))
  if(n<1.or.n>1000000) error stop 'Invalid observation record count'
  allocate(lat(n),lon(n),aod(n),sigma(n),seconds(n),dates(n),qc(n),out(nreal+nchan,n))
  call realvar('latitude',lat,'degrees_north')
  call realvar('longitude',lon,'degrees_east')
  call realvar('aod',aod,'1')
  call realvar('error_stddev',sigma,'1')
  call realvar('seconds_utc',seconds,'seconds since 00:00:00 UTC on date_yyyymmdd')
  call intvar('date_yyyymmdd',dates)
  call intvar('qc',qc)
  call ck(nf90_close(nc))
  q_reject=0; t_reject=0; space_reject=0; value_reject=0
  nread=n
  do i=1,n
     if(qc(i)/=0) then
        q_reject=q_reject+1
        cycle
     endif
     if(.not.all(ieee_is_finite([lat(i),lon(i),aod(i),sigma(i),seconds(i)]))) then
        value_reject=value_reject+1
        cycle
     endif
     if(abs(lat(i))>90.or.abs(lon(i))>180.or.aod(i)<0.or.sigma(i)<=0.or. &
        seconds(i)<0.or.seconds(i)>=86400) then
        value_reject=value_reject+1
        cycle
     endif
     year=dates(i)/10000; month=mod(dates(i)/100,100); day=mod(dates(i),100)
     if(year<1900.or.year>2100.or.month<1.or.month>12) error stop 'Invalid AOD date'
     days=[31,28,31,30,31,30,31,31,30,31,30,31]
     if(mod(year,4)==0.and.(mod(year,100)/=0.or.mod(year,400)==0)) days(2)=29
     if(day<1.or.day>days(month)) error stop 'Invalid AOD day'
     idate5=[year,month,day,0,0]
     call w3fs21(idate5,nmind)
     tdiff=(real(nmind,r_kind)-gstime)*r60inv+seconds(i)/3600._r_kind
     ! setupaod/call_crtm expect hours since window BEGIN, not analysis.
     ! Diagnostic output subtracts time_offset to recover analysis-relative time.
     t4dv=real(nmind-iwinbgn,r_kind)*r60inv+seconds(i)/3600._r_kind
     if(abs(tdiff)>twind) then
        t_reject=t_reject+1
        cycle
     endif
     lon360=modulo(lon(i),360._r_kind)
     call tll2xy(lon360*deg2rad,lat(i)*deg2rad,x,y,outside)
     if(outside) then
        space_reject=space_reject+1
        cycle
     endif
     ndata=ndata+1
     out(:,ndata)=rmiss_single
     out(1,ndata)=source_id
     out(2,ndata)=t4dv
     out(3,ndata)=x; out(4,ndata)=y
     out(5,ndata)=lon360; out(6,ndata)=lat(i)
     out(7:11,ndata)=0._r_kind ! Unused solar/surface metadata in AOD-only operator.
     out(12,ndata)=sigma(i); out(13,ndata)=wave
     out(nreal+4,ndata)=aod(i)
  enddo
  nodata=ndata
  call count_obs(ndata,nreal+nchan,ilat,ilon,out,nobs)
  write(lunout) obstype,sis,nreal,nchan,ilat,ilon
  write(lunout) ((out(k,i),k=1,nreal+nchan),i=1,ndata)
  write(6,*) 'GRID_AOD source=',trim(source),' local_id=',source_id, &
             ' read/kept/QC/time/space/value=',nread,ndata,q_reject,t_reject,space_reject,value_reject
contains
  subroutine ck(status)
    integer,intent(in):: status
    if(status/=nf90_noerr) then
       write(6,*) 'GRID_AOD NETCDF ERROR: ',trim(nf90_strerror(status))
       error stop 'grid_aod metadata/read failed'
    endif
  end subroutine
  subroutine checkshape(name)
    character(*),intent(in):: name
    integer:: rank,dims(nf90_max_var_dims),status
    call ck(nf90_inq_varid(nc,name,v))
    call ck(nf90_inquire_variable(nc,v,ndims=rank,dimids=dims))
    if(rank/=1) error stop 'AOD variable must be a vector'
    if(dims(1)/=dim) error stop 'AOD observation dimension mismatch'
    ! NetCDF-Fortran does not apply CF packing automatically. Fail closed so
    ! external vectors cannot silently disagree with Python's decoded values.
    status=nf90_inquire_attribute(nc,v,'scale_factor')
    if(status==nf90_noerr) error stop 'Packed AOD vectors are unsupported'
    if(status/=nf90_enotatt) call ck(status)
    status=nf90_inquire_attribute(nc,v,'add_offset')
    if(status==nf90_noerr) error stop 'Packed AOD vectors are unsupported'
    if(status/=nf90_enotatt) call ck(status)
    status=nf90_inquire_attribute(nc,v,'_Unsigned')
    if(status==nf90_noerr) error stop 'Unsigned reinterpretation is unsupported'
    if(status/=nf90_enotatt) call ck(status)
  end subroutine
  subroutine realvar(name,values,units)
    character(*),intent(in):: name,units
    real(r_kind),intent(out):: values(:)
    character(96):: found_units
    integer:: status,xtype
    real(r_kind):: missing
    call checkshape(name)
    call ck(nf90_inquire_variable(nc,v,xtype=xtype))
    if(xtype/=nf90_float.and.xtype/=nf90_double) error stop 'Physical AOD vectors require float storage'
    call ck(nf90_get_att(nc,v,'units',found_units))
    if(trim(found_units)/=units) error stop 'AOD variable units mismatch'
    call ck(nf90_get_var(nc,v,values))
    where(values==real(nf90_fill_double,r_kind)) values=ieee_value(0._r_kind,ieee_quiet_nan)
    where(values==real(nf90_fill_float,r_kind)) values=ieee_value(0._r_kind,ieee_quiet_nan)
    status=nf90_get_att(nc,v,'_FillValue',missing)
    if(status==nf90_noerr) then
       where(values==missing) values=ieee_value(0._r_kind,ieee_quiet_nan)
    else if(status/=nf90_enotatt) then
       call ck(status)
    endif
    status=nf90_get_att(nc,v,'missing_value',missing)
    if(status==nf90_noerr) then
       where(values==missing) values=ieee_value(0._r_kind,ieee_quiet_nan)
    else if(status/=nf90_enotatt) then
       call ck(status)
    endif
  end subroutine
  subroutine intvar(name,values)
    character(*),intent(in):: name
    integer,intent(out):: values(:)
    integer:: xtype
    call checkshape(name)
    call ck(nf90_inquire_variable(nc,v,xtype=xtype))
    if(xtype/=nf90_byte.and.xtype/=nf90_short.and.xtype/=nf90_int.and.xtype/=nf90_int64) &
      error stop 'QC and date vectors require signed integer storage'
    call ck(nf90_get_var(nc,v,values))
  end subroutine
end subroutine
