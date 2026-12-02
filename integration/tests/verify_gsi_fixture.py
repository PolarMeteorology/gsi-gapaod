"""Audit tutorial aerosol increments and native GSI AOD diagnostics read-only."""
import argparse
import json
import re
from pathlib import Path

import netCDF4
import numpy as np
from scipy.io import FortranFile, FortranEOFError

from fixture_support import SPECIES, sha256


def minimization_summary(text):
    values = re.findall(r'Initial gradient norm\s*=\s*([-+0-9.EeDd]+)', text)
    gradients = [float(value.replace('D', 'E').replace('d', 'e')) for value in values]
    steps = re.findall(r'cost,grad,step,b,step\?\s*=\s*(\d+)\s+(\d+)', text)
    return {'initial_gradient_norms': gradients,
            'nonzero_initial_gradient': bool(gradients) and all(np.isfinite(g) and g > 0 for g in gradients),
            'positive_inner_iterations': sum(int(inner) > 0 for _, inner in steps)}


def diagnostic(path, shared_header=None, include_records=False):
    with FortranFile(path, 'r', header_dtype='>u4') as stream:
        try:
            first = stream.read_record('u1').tobytes()
        except FortranEOFError:
            first = b''
        pending = None
        if len(first) == 68:
            header = first
            channel_headers = [stream.read_record('u1').tobytes() for _ in range(20)]
        elif shared_header is not None:
            # GSI writes the header on only one rank per sensor/iteration.
            header, channel_headers = shared_header
            pending = np.frombuffer(first, '>f4') if first else None
        else:
            raise ValueError(f'Missing shared AOD header for rank file: {path}')
        sensor = header[:20].decode().strip()
        platform = header[20:30].decode().strip()
        kind = header[30:40].decode().strip()
        iteration, nch, analysis, nreal, ipchan, nsig, offset = np.frombuffer(header[40:], '>i4')
        if kind not in ('modis_aod', 'grid_aod') or nch != 20 or nreal != 5 or ipchan != 4:
            raise ValueError('Unexpected tutorial diagnostic schema')
        ids = [int(np.frombuffer(raw[16:], '>i4')[1]) for raw in channel_headers]
        if ids != list(range(1, 21)):
            raise ValueError('Unexpected channel order')
        collected = []
        metadata = []
        while True:
            try:
                if pending is not None:
                    raw, pending = pending, None
                else:
                    raw = stream.read_record('>f4')
            except FortranEOFError:
                break
            if (len(raw)-1-nreal) % nch:
                raise ValueError('Unexpected record size')
            channels = raw[1+nreal:].reshape((-1, nch), order='F')
            collected.append(channels[:4, 3].copy())
            # GSI writes psfc BEFORE diagbuf(lat, lon, time, solar angles).
            metadata.append(raw[1:4].astype(float).tolist())
    rows = np.asarray(collected, dtype=float).reshape((-1, 4))
    accepted = np.isfinite(rows).all(axis=1) & (rows[:, 2] > 0) & (rows[:, 3] == 0)
    accepted_rows = rows[accepted]
    report = {'file': str(path), 'sensor': sensor, 'platform': platform, 'kind': kind,
            'iteration': int(iteration), 'analysis': int(analysis),
            'channel': 4, 'records': len(rows), 'positive_weight_qc0': int(accepted.sum()),
            'accepted_departure_rmse': float(np.sqrt(np.mean(accepted_rows[:, 1]**2))) if len(accepted_rows) else None,
            'accepted_departure_bias': float(np.mean(accepted_rows[:, 1])) if len(accepted_rows) else None,
            'accepted_observed_aod_range': [float(accepted_rows[:, 0].min()), float(accepted_rows[:, 0].max())] if len(accepted_rows) else None}
    if include_records:
        report['record_details'] = [dict(latitude=m[0], longitude=m[1], time_hours=m[2],
                                        aod=r[0], departure=r[1], inverse_sigma=r[2], qc=r[3])
                                    for m, r in zip(metadata, rows)]
    return report

def audit(directory):
    with (directory/'inputs.json').open() as stream:
        inputs = json.load(stream)
    report = {'run': str(directory), 'scientific_validation_passed': False,
              'note': 'Numerical analysis audit only; does not establish independent scientific skill. See input and execution manifests for date, product and synthetic/real status.',
              'source_hashes_unchanged': all(sha256(Path(v['source'])) == v['sha256']
                                           for v in inputs.values() if 'source' in v),
              'species': {}, 'changed_other_variables': [], 'diagnostics': []}
    report['minimization'] = minimization_summary((directory/'stdout.log').read_text())
    with netCDF4.Dataset(inputs['wrf_inout']['source']) as original, netCDF4.Dataset(directory/'wrf_inout') as result:
        for name in original.variables:
            a, b = np.asarray(original[name][:]), np.asarray(result[name][:])
            if name in SPECIES:
                delta = b.astype(float)-a.astype(float)
                report['species'][name] = {
                    'changed_cells': int(np.count_nonzero(delta)),
                    # Field-scale threshold rejects floor/round-trip differences.
                    'cells_above_roundoff': int(np.count_nonzero(np.abs(delta) >
                        10*np.finfo(a.dtype).eps*max(float(np.max(np.abs(a))), 1.e-30))),
                    'max_absolute_increment': float(np.max(np.abs(delta))),
                    'finite': bool(np.isfinite(b).all()), 'negative_cells': int((b < 0).sum()),
                    'initial_negative_cells': int((a < 0).sum())}
            elif not (np.array_equal(a, b, equal_nan=True) if a.dtype.kind in 'fci'
                      else np.array_equal(a, b)):
                report['changed_other_variables'].append(name)
    groups = {}
    for path in sorted([*directory.glob('pe*.modis_aod_*'), *directory.glob('pe*.grid_aod_*')]):
        if path.is_file() and path.name[-2:] in ('01', '03'):
            groups.setdefault(path.name.split('.', 1)[1], []).append(path)
    for paths in groups.values():
        shared_header = None
        for path in paths:
            if path.stat().st_size == 0:
                continue
            with FortranFile(path, 'r', header_dtype='>u4') as stream:
                first = stream.read_record('u1').tobytes()
                if len(first) == 68:
                    shared_header = (first, [stream.read_record('u1').tobytes() for _ in range(20)])
                    break
        if shared_header is None:
            raise ValueError(f'No diagnostic header in group: {paths}')
        for path in paths:
            report['diagnostics'].append(diagnostic(path, shared_header))
    report['nontrivial_aerosol_update'] = any(v['cells_above_roundoff'] > 0 for v in report['species'].values())
    return report
