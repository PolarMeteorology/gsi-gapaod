"""Synthetic format tests; no compiled GSI, CRTM, or WRF is needed."""
import struct
import hashlib

import numpy as np
import pytest

from gsi_gapaod.gsi_binary import DiagnosticError, read_iteration


def record(payload, endian=">"):
    marker = struct.pack(endian + "I", len(payload))
    return marker + payload + marker


def diagnostic_bytes(rows, iteration=1, with_header=True, wavelength=550.0, endian=">"):
    """Create the documented 20-channel four-value record schema."""
    blob = b""
    if with_header:
        header = (b"test_sensor".ljust(20) + b"test".ljust(10) + b"grid_aod".ljust(10) +
                  np.asarray([iteration, 20, 2012041812, 5, 4, 44, 0], dtype=endian + "i4").tobytes())
        blob += record(header, endian)
        for number in range(1, 21):
            values = np.asarray([1.0, 1.0, 1e7 / wavelength, 0.05], dtype=endian + "f4")
            integers = np.asarray([1, number, 23], dtype=endian + "i4")
            blob += record(values.tobytes() + integers.tobytes(), endian)
    for lat, lon, hours, aod, departure, inverse_sigma, qc in rows:
        payload = np.zeros(86, dtype=endian + "f4")
        payload[:4] = [1000, lat, lon, hours]
        payload[18:22] = [aod, departure, inverse_sigma, qc]
        blob += record(payload.tobytes(), endian)
    return blob


ROWS = [[30.125, 21.725, 0, 0.8, 0.25, 4.0, 0], [31.125, 22.725, 0, 0.2, -0.1, 10, 0]]


def test_shared_header_empty_rank_and_big_endian(tmp_path):
    (tmp_path / "pe0000.grid_aod_test_01").write_bytes(diagnostic_bytes(ROWS[:1]))
    (tmp_path / "pe0001.grid_aod_test_01").write_bytes(b"")
    (tmp_path / "pe0002.grid_aod_test_01").write_bytes(diagnostic_bytes(ROWS[1:], with_header=False))
    batch = read_iteration(tmp_path)
    assert batch.header.analysis_time == 2012041812
    assert batch.header.wavelength_nm == pytest.approx(550, abs=5e-5)
    np.testing.assert_allclose(batch.rows, ROWS, atol=2e-6)
    assert batch.files[1]["records"] == 0
    assert batch.files[1]["sha256"] == hashlib.sha256(b"").hexdigest()


@pytest.mark.parametrize("problem", ["truncated", "marker", "endian", "wavelength", "nonfinite", "fractional_qc"])
def test_malformed_files_fail_closed(tmp_path, problem):
    data = diagnostic_bytes(ROWS)
    if problem == "truncated":
        data = data[:-1]
    elif problem == "marker":
        data = data[:-4] + struct.pack(">I", 3)
    elif problem == "endian":
        data = diagnostic_bytes(ROWS, endian="<")
    elif problem == "wavelength":
        data = diagnostic_bytes(ROWS, wavelength=500)
    elif problem in ("nonfinite", "fractional_qc"):
        rows = np.asarray(ROWS)
        rows[0, 4 if problem == "nonfinite" else 6] = np.nan if problem == "nonfinite" else 0.5
        data = diagnostic_bytes(rows)
    (tmp_path / "pe0000.grid_aod_test_01").write_bytes(data)
    with pytest.raises(DiagnosticError):
        read_iteration(tmp_path)


def test_headerless_group_rejected(tmp_path):
    (tmp_path / "pe0000.grid_aod_test_01").write_bytes(diagnostic_bytes(ROWS, with_header=False))
    with pytest.raises(DiagnosticError, match="No shared"):
        read_iteration(tmp_path)


def test_mixed_sensors_rejected(tmp_path):
    (tmp_path / "pe0000.grid_aod_a_01").write_bytes(diagnostic_bytes(ROWS))
    (tmp_path / "pe0001.grid_aod_b_01").write_bytes(diagnostic_bytes(ROWS))
    with pytest.raises(DiagnosticError, match="Mixed"):
        read_iteration(tmp_path)


def test_mismatched_header_iteration_rejected(tmp_path):
    (tmp_path / "pe0000.grid_aod_test_03").write_bytes(diagnostic_bytes(ROWS, iteration=1))
    with pytest.raises(DiagnosticError, match="iteration"):
        read_iteration(tmp_path, "03")


def test_invalid_header_calendar_date_rejected(tmp_path):
    data = bytearray(diagnostic_bytes(ROWS))
    # Header integer 3 follows its 40 ASCII bytes and two four-byte integers.
    struct.pack_into(">i", data, 4 + 40 + 8, 2012023112)
    (tmp_path / "pe0000.grid_aod_test_01").write_bytes(data)
    with pytest.raises(DiagnosticError, match="date/time"):
        read_iteration(tmp_path)
