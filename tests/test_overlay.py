"""Portable overlay guards; real Fortran compile is a separate optional check."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("build_gsi_overlay", REPO / "scripts/build_gsi_overlay.py")
overlay = importlib.util.module_from_spec(spec)
spec.loader.exec_module(overlay)


def test_exact_patch() -> None:
    patch = "--- a/a\n+++ b/a\n@@ -1,3 +1,3 @@\n first\n-old\n+new\n last\n"
    assert overlay.apply_exact_diff("first\nold\nlast\n", patch) == "first\nnew\nlast\n"
    with pytest.raises(ValueError, match="context"):
        overlay.apply_exact_diff("first\nwrong\nlast\n", patch)


def test_patch_malformed_hunk_rejected() -> None:
    with pytest.raises(ValueError):
        overlay.apply_exact_diff("old\n", "--- a/a\n+++ b/a\n@@ -1,2 +1 @@\n-old\n+new\n")


def test_distributed_sources_match_manifest() -> None:
    manifest = json.loads((REPO / "integration/manifest.json").read_text())
    for section in ("patches", "additions"):
        for entry in manifest[section].values():
            assert overlay.sha256(REPO / entry["path"]) == entry["sha256"]
    assert manifest["crtm_version"] == "v2.3.0"
    assert set(overlay.ORDER) == set(manifest["baseline_sha256"]) | set(manifest["additions"])


def test_existing_output_is_protected(tmp_path: Path) -> None:
    with pytest.raises(FileExistsError):
        overlay.stage(tmp_path / "missing_source", tmp_path)


def test_wrong_upstream_fails_before_output_created(tmp_path: Path) -> None:
    source = tmp_path / "source"
    (source / "src").mkdir(parents=True)
    manifest = json.loads((REPO / "integration/manifest.json").read_text())
    first = next(iter(manifest["baseline_sha256"]))
    (source / "src" / first).write_text("wrong version\n")
    out = tmp_path / "overlay"
    with pytest.raises(ValueError, match="SHA-256"):
        overlay.stage(source, out)
    assert not out.exists()


def test_link_preserves_static_library_order(tmp_path: Path) -> None:
    link = tmp_path / "src/CMakeFiles/gsi.x.dir/link.txt"
    link.parent.mkdir(parents=True)
    link.write_text("/usr/bin/gfortran main.o -o ../bin/gsi.x ../lib/libgsilib_shrd.a ../lib/libgsilib_wrf.a ../lib/libgsilib_shrd.a\n")
    command = overlay.link_recipe(tmp_path, [Path("/tmp/custom.o")], Path("/tmp/new.x"))
    assert command[command.index("-o") + 1] == "/tmp/new.x"
    assert command.index("/tmp/custom.o") < command.index("../lib/libgsilib_shrd.a")
    assert command.count("../lib/libgsilib_shrd.a") == 2


def test_rejects_non_gnu_link_recipe(tmp_path: Path) -> None:
    link = tmp_path / "src/CMakeFiles/gsi.x.dir/link.txt"
    link.parent.mkdir(parents=True)
    link.write_text("unknown_compiler -o old.x ../lib/libgsilib_shrd.a\n")
    with pytest.raises(ValueError, match="GNU"):
        overlay.link_recipe(tmp_path, [], Path("/tmp/new.x"))
