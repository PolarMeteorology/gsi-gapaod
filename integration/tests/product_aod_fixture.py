"""Synthetic interface fixtures. NEVER converts actual thesis products to DA."""
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

PRODUCTS = ('cams', 'maiac', 'cf_rf_oi')
WAVELENGTH_NM = 553.32873922120928  # Explicit existing CRTM reference band, not exact 550 nm.


def write_fixture(path, background, product, error_scale=1., invalid_case=None,
                  wavelength_nm=WAVELENGTH_NM):
    if wavelength_nm not in (WAVELENGTH_NM, 550.):
        raise ValueError('Unsupported synthetic spectral mode')
    if product not in PRODUCTS or not np.isfinite(error_scale) or error_scale <= 0:
        raise ValueError('Invalid synthetic product or error scale')
    with netCDF4.Dataset(background) as ds:
        dates = netCDF4.chartostring(ds['Times'][:]).tolist()
        if dates != ['2012-06-03_18:00:00']:
            raise ValueError('Fixture ONLY supports the archived June US tutorial')
        lat = np.asarray(ds['XLAT'][0])
        lon = np.asarray(ds['XLONG'][0])
    n = 12
    points = [(35, 35), (60, 55), (85, 75)]
    lats = np.full(n, lat[60, 55], dtype='f8')
    lons = np.full(n, lon[60, 55], dtype='f8')
    for i, (y, x) in enumerate(points):
        lats[i], lons[i] = lat[y, x], lon[y, x]
    aod = np.full(n, .4, dtype='f8')
    aod[2] = 0.  # Zero AOD is valid, distinct from missing or negative AOD.
    sigma = np.full(n, .1*error_scale, dtype='f8')
    sigma[:3] = np.array([.05, .1, .2])*error_scale
    seconds = np.full(n, 18*3600., dtype='f8')
    seconds[:3] += np.array([-1800., 0., 1800.])
    dates = np.full(n, 20120603, dtype='i4')
    qc = np.zeros(n, dtype='i4')
    qc[3] = 1
    if invalid_case == 'floating_qc':
        qc = qc.astype('f8')
        qc[0] = .5  # Must not be silently truncated to accepted QC zero.
    sigma[4] = 0.
    dates[5] = 20110603
    lats[6], lons[6] = 0., 0.
    aod[7], aod[8], seconds[9] = np.nan, -.1, np.nan
    aod[10] = 9999.  # Positive explicit fill value must not become an observation.
    sigma[11] = netCDF4.default_fillvals['f8']
    attrs = dict(schema_version=2 if wavelength_nm==550. else 1, synthetic_test=1, source_product=product,
                 time_representation='instantaneous_utc', error_model='synthetic_known_sigma',
                 spatial_handling='independent_synthetic_points', wavelength_nm=wavelength_nm,
                 operator_band_reference='v.modis_terra channel 4; computational band ONLY, not observation origin',
                 warning='SYNTHETIC test, not measured CAMS/MAIAC/CF-RF-OI and not April 2012')
    if invalid_case == 'real_gate': attrs['synthetic_test'] = 0
    if invalid_case == 'pilot_flag': attrs['exploratory_real_data_pilot'] = 1
    if invalid_case == 'source_mismatch': attrs['source_product'] = 'wrong'
    if wavelength_nm==550.:
        attrs['operator_band_reference']='monochromatic 550 nm aerosol LUT; channel slot carrier ONLY, not satellite origin'
    if invalid_case == 'wavelength': attrs['wavelength_nm'] = 470. if wavelength_nm==550. else 550.
    with netCDF4.Dataset(path, 'w', clobber=False) as ds:
        ds.setncatts(attrs)
        ds.createDimension('observation', n)
        for name, values, units in (
            ('latitude', lats, 'degrees_north'), ('longitude', lons, 'degrees_east'),
            ('aod', aod, '1'), ('error_stddev', sigma, '1'),
            ('seconds_utc', seconds, 'seconds since 00:00:00 UTC on date_yyyymmdd'),
            ('date_yyyymmdd', dates, None), ('qc', qc, None)):
            v = ds.createVariable(name, values.dtype, ('observation',),
                                  **({'fill_value': 9999.} if name == 'aod' else {}))
            v[:] = values
            if units:
                v.units = 'invalid' if invalid_case == 'units' and name == 'error_stddev' else units
            if invalid_case == 'packed' and name == 'aod':
                v.scale_factor = 2.  # Reader must reject unsupported CF packing.
            if invalid_case == 'unsigned' and name == 'qc':
                v._Unsigned = 'true'
    return {'synthetic_test_only': True, 'product': product, 'error_scale': error_scale,
            'wavelength_nm': wavelength_nm,
            'input_records': n, 'expected_kept': 3,
            'expected_rejections': {'qc': 1, 'time': 1, 'space': 1, 'value': 6},
            'expected_lat': lats[:3].tolist(), 'expected_lon': (lons[:3] % 360).tolist(),
            'expected_aod': aod[:3].tolist(), 'expected_sigma': sigma[:3].tolist(),
            'expected_time_hours': [-.5, 0., .5], 'invalid_case': invalid_case}
