"""Strict reader for archived big-endian GSI grid-AOD diagnostics.

Supported schema: 20 channels, five real metadata fields, four diagnostics per
channel; channel 4 is the 550 nm channel. The reader is intentionally not a
general-purpose reader for every GSI release. MPI duplicates are returned, not
silently discarded; :mod:`gsi_gapaod.diagnostics` validates them against input
observation identities before deduplication.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from datetime import datetime
import hashlib
from pathlib import Path
import struct

import numpy as np

COLUMNS = ("latitude", "longitude", "time_hours", "aod", "departure", "inverse_sigma", "qc")


class DiagnosticError(ValueError):
    """A file is malformed, unsupported, or scientifically inconsistent."""


@dataclass(frozen=True)
class DiagnosticHeader:
    sensor: str
    platform: str
    kind: str
    iteration: int
    analysis_time: int
    channels: int
    metadata_reals: int
    values_per_channel: int
    levels: int
    offset: int
    wavelength_nm: float


@dataclass
class DiagnosticBatch:
    header: DiagnosticHeader
    rows: np.ndarray
    files: list[dict]

    def metadata(self) -> dict:
        return {"header": asdict(self.header), "files": self.files,
                "raw_records": int(len(self.rows))}


def _record(blob: bytes, position: int, path: Path) -> tuple[bytes, int]:
    if position + 4 > len(blob):
        raise DiagnosticError(f"Truncated Fortran record marker: {path}")
    size = struct.unpack_from(">I", blob, position)[0]
    end = position + 4 + size
    if end + 4 > len(blob):
        raise DiagnosticError(f"Truncated record or unsupported endian/marker: {path}")
    if struct.unpack_from(">I", blob, end)[0] != size:
        raise DiagnosticError(f"Fortran leading/trailing marker mismatch: {path}")
    return blob[position + 4:end], end + 4


def _header(blob: bytes, path: Path) -> tuple[DiagnosticHeader, tuple[bytes, ...], int]:
    raw, position = _record(blob, 0, path)
    if len(raw) != 68:
        raise DiagnosticError(f"Expected 68-byte diagnostic header: {path}")
    try:
        sensor, platform, kind = (raw[:20].decode("ascii").strip(),
                                   raw[20:30].decode("ascii").strip(),
                                   raw[30:40].decode("ascii").strip())
    except UnicodeDecodeError as error:
        raise DiagnosticError(f"Non-ASCII diagnostic header: {path}") from error
    iteration, nch, analysis, nreal, ipchan, nsig, offset = map(int, np.frombuffer(raw[40:], ">i4"))
    if kind != "grid_aod" or nch != 20 or nreal != 5 or ipchan != 4 or nsig < 1 or offset != 0:
        raise DiagnosticError(f"Unsupported grid-AOD diagnostic schema: {path}")
    try:
        stamp = datetime.strptime(str(analysis), "%Y%m%d%H")
    except ValueError as error:
        raise DiagnosticError(f"Invalid diagnostic analysis date/time: {path}") from error
    if len(str(analysis)) != 10 or not 1900 <= stamp.year <= 2100 or not sensor or not platform:
        raise DiagnosticError(f"Unsupported analysis date or missing sensor/platform identity: {path}")
    channels = []
    for number in range(1, 21):
        channel, position = _record(blob, position, path)
        if len(channel) != 28 or int(np.frombuffer(channel[16:], ">i4")[1]) != number:
            raise DiagnosticError(f"Invalid channel header/order: {path}, channel {number}")
        channels.append(channel)
    wavenumber = float(np.frombuffer(channels[3][:16], ">f4")[2])
    if not np.isfinite(wavenumber) or wavenumber <= 0:
        raise DiagnosticError(f"Invalid channel-4 wavenumber: {path}")
    wavelength = 1e7 / wavenumber
    if abs(wavelength - 550.0) > 5e-5:
        raise DiagnosticError(f"Expected verified 550 nm channel, got {wavelength}: {path}")
    header = DiagnosticHeader(sensor, platform, kind, iteration, analysis, nch,
                              nreal, ipchan, nsig, offset, wavelength)
    return header, (raw, *channels), position


def read_iteration(directory: str | Path, iteration: str = "01") -> DiagnosticBatch:
    """Read all rank files for one iteration, preserving every input record.

    Empty rank files are valid. A complete matching shared header must exist on
    at least one rank. Corrupt records, mixed sensors, and mismatching headers
    fail closed. Fortran markers are four-byte unsigned, big-endian integers.
    """
    directory = Path(directory)
    if iteration not in ("01", "03"):
        raise ValueError("Supported iteration suffixes are '01' and '03'")
    paths = sorted(directory.glob(f"pe*.grid_aod_*_{iteration}"))
    if not paths:
        raise DiagnosticError(f"No grid-AOD iteration {iteration} diagnostics in {directory}")
    groups = {p.name.split(".", 1)[1] for p in paths}
    if len(groups) != 1:
        raise DiagnosticError(f"Mixed grid-AOD sensor groups in {directory}: {sorted(groups)}")
    header = signature = None
    for path in paths:
        with path.open("rb") as stream:
            marker = stream.read(4)
        if marker and len(marker) != 4:
            raise DiagnosticError(f"Truncated first record marker: {path}")
        if marker and struct.unpack(">I", marker)[0] == 68:
            candidate, raw_signature, _ = _header(path.read_bytes(), path)
            if header is not None and (candidate != header or raw_signature != signature):
                raise DiagnosticError(f"Conflicting shared diagnostic headers: {path}")
            header, signature = candidate, raw_signature
    if header is None:
        raise DiagnosticError(f"No shared diagnostic header for iteration {iteration}")
    if header.iteration != int(iteration):
        raise DiagnosticError(f"Header iteration does not match suffix {iteration}")
    # Fixed row = psfc + metadata + channel-major 20 x 4 payload.
    width = 1 + header.metadata_reals + header.channels * header.values_per_channel
    payload_bytes = width * 4
    dtype = np.dtype([("leading", ">u4"), ("payload", ">f4", (width,)), ("trailing", ">u4")])
    pieces, files = [], []
    for path in paths:
        blob = path.read_bytes()
        position = 0
        if blob and len(blob) >= 4 and struct.unpack_from(">I", blob)[0] == 68:
            candidate, raw_signature, position = _header(blob, path)
            if candidate != header or raw_signature != signature:
                raise DiagnosticError(f"Conflicting diagnostic header: {path}")
        remaining = len(blob) - position
        if remaining % dtype.itemsize:
            raise DiagnosticError(f"Truncated/unsupported observation record size: {path}")
        records = np.frombuffer(blob, dtype=dtype, count=remaining // dtype.itemsize, offset=position)
        if np.any(records["leading"] != payload_bytes) or np.any(records["trailing"] != payload_bytes):
            raise DiagnosticError(f"Invalid observation record markers: {path}")
        payload = records["payload"]
        start = 1 + header.metadata_reals + 3 * header.values_per_channel
        rows = payload[:, [1, 2, 3, start, start + 1, start + 2, start + 3]].astype(float)
        if not np.isfinite(rows).all():
            raise DiagnosticError(f"Non-finite selected channel/metadata: {path}")
        if np.any(rows[:, 5] < 0) or np.any(rows[:, 6] != np.rint(rows[:, 6])):
            raise DiagnosticError(f"Invalid inverse uncertainty or QC code: {path}")
        pieces.append(rows)
        files.append({"name": path.name, "bytes": len(blob), "records": len(rows),
                      "sha256": hashlib.sha256(blob).hexdigest()})
    return DiagnosticBatch(header, np.concatenate(pieces), files)
