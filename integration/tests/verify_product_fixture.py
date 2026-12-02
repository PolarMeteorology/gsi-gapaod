"""Assert source, QC, time, value, and external sigma survive the full GSI path."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
from scipy.io import FortranFile

from verify_gsi_fixture import audit, diagnostic


def verify(directory):
    expected = json.loads((directory/'synthetic_expectations.json').read_text())
    execution = json.loads((directory/'execution.json').read_text())
    assert not expected['invalid_case']
    assert execution['returncode'] == 0 and not execution['timeout']
    report = audit(directory)
    assert report['source_hashes_unchanged'] and report['nontrivial_aerosol_update']
    assert all(v['finite'] and not v['negative_cells'] for v in report['species'].values())
    log = (directory/'stdout.log').read_text()
    counts = re.search(r'read/kept/QC/time/space/value=\s*((?:\d+\s*){6})', log)
    assert counts, 'Missing reader counters'
    actual = list(map(int, counts.group(1).split()))
    wanted = [expected['input_records'], expected['expected_kept']] + [
        expected['expected_rejections'][k] for k in ('qc', 'time', 'space', 'value')]
    assert actual == wanted, (actual, wanted)
    report['synthetic_test_only'] = True
    report['note'] = 'Synthetic product-aware interface test on archived US background; NOT real-product DA.'
    report['reader_counts'] = actual
    report['source_product'] = expected['product']
    report['roundtrip'] = {}
    for iteration in ('01', '03'):
        files = sorted(directory.glob('pe*.grid_aod_*_'+iteration))
        shared = None
        for path in files:
            if not path.stat().st_size:
                continue
            with FortranFile(path, 'r', header_dtype='>u4') as stream:
                first = stream.read_record('u1').tobytes()
                if len(first) == 68:
                    shared = (first, [stream.read_record('u1').tobytes() for _ in range(20)])
                    break
        assert shared is not None
        if 'wavelength_nm' in expected:
            spectrum = np.frombuffer(shared[1][3][:16], '>f4')
            np.testing.assert_allclose(1.e7/float(spectrum[2]), expected['wavelength_nm'],
                                       rtol=0, atol=5.e-5)
            if expected['wavelength_nm'] == 550.:
                np.testing.assert_allclose(float(spectrum[0])/float(spectrum[2]),
                                           29.9792458, rtol=2.e-7)
        rows = []
        for path in files:
            d = diagnostic(path, shared, include_records=True)
            assert d['platform'] == expected['product'] and d['kind'] == 'grid_aod'
            rows.extend(d['record_details'])
        rows.sort(key=lambda x: x['latitude'])
        assert len(rows) == expected['expected_kept']
        for key, target in [('latitude', 'expected_lat'), ('longitude', 'expected_lon'),
                            ('time_hours', 'expected_time_hours'), ('aod', 'expected_aod')]:
            np.testing.assert_allclose([r[key] for r in rows], expected[target], rtol=0., atol=2e-5)
        np.testing.assert_allclose([r['inverse_sigma'] for r in rows],
                                   1/np.array(expected['expected_sigma']), rtol=1e-6)
        assert all(r['qc'] == 0 for r in rows)
        report['roundtrip'][iteration] = rows
    report['source_time_value_external_sigma_roundtrip_passed'] = True
    return report
