import json
import subprocess
import sys

from gsi_gapaod import __version__
from gsi_gapaod.cli import main, _report


def test_module_version():
    result = subprocess.run([sys.executable, "-m", "gsi_gapaod", "--version"], capture_output=True, text=True)
    assert result.returncode == 0
    assert result.stdout.strip() == __version__


def test_missing_file_returns_error(capsys, tmp_path):
    assert main(["validate", str(tmp_path / "missing.nc")]) == 2
    assert "gsi-gapaod:" in capsys.readouterr().err


def test_report_is_exclusive_and_strict(tmp_path):
    import pytest
    target = tmp_path / "report.json"
    _report({"value": 1}, target)
    with pytest.raises(FileExistsError):
        _report({"value": 2}, target)
    assert json.loads(target.read_text()) == {"value": 1}
    with pytest.raises(ValueError):
        _report({"value": float("nan")}, tmp_path / "invalid.json")
    assert not (tmp_path / "invalid.json").exists()


def test_existing_report_rejected_before_task(capsys, tmp_path):
    report = tmp_path / "report.json"
    report.write_text("unchanged")
    assert main(["prepare", "missing.json", str(tmp_path / "obs.nc"), "--report", str(report)]) == 2
    assert "overwrite" in capsys.readouterr().err
    assert report.read_text() == "unchanged"


def test_data_and_report_same_path_rejected_before_task(capsys, tmp_path):
    output = tmp_path / "observations.nc"
    assert main(["prepare", "missing.json", str(output), "--report", str(output)]) == 2
    assert "destinations must differ" in capsys.readouterr().err
    assert not output.exists()


def test_summary_empty_report_list_has_clear_error(capsys, tmp_path):
    empty = tmp_path / "empty.json"
    empty.write_text("{}")
    assert main(["summarize", str(empty)]) == 2
    assert "gsi-gapaod:" in capsys.readouterr().err
