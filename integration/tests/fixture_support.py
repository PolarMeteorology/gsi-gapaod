"""Original synthetic DTC fixture helpers; no model downloads or forecasts."""
import hashlib
import json
from pathlib import Path
import shutil
from string import Template

SPECIES = ["sulf", "BC1", "BC2", "OC1", "OC2"] + [f"DUST_{i}" for i in range(1, 6)] + [f"SEAS_{i}" for i in range(1, 5)] + ["P25"]

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def render_namelist(text):
    lines = text.strip().splitlines()
    if lines[0] != "cat <<EOF > gsiparm.anl" or lines[-1] != "EOF":
        raise ValueError("Unexpected upstream template; manual review required")
    body = "\n".join(line for line in lines[1:-1]
                     if not line.strip().startswith("pm25bufr"))
    body = Template(body).substitute(
        bk_core_arw=".true.", bk_core_cmaq=".false.",
        bk_if_netcdf=".true.", bk_laeroana_gocart=".true.",
        bk_wrf_pm2_5=".false.", ANAL_TIME="2012060318")
    # Enable diagnostics without changing the tutorial assimilation configuration.
    return body.replace("diag_aero=.false.", "diag_aero=.true.") + "\n"


def input_map(source, background, coeff_dir, tau_dir, gsi_exe):
    fix = source / "fix"
    files = {
        "gsi.x": gsi_exe,
        "wrf_inout": background,
        "anavinfo": fix / "anavinfo_wrfchem_gocart",
        "berror_stats": fix / "Big_Endian/wrf_chem_berror_big_endian",
        "berror_stats_chem": fix / "Big_Endian/wrf_chem_berror_big_endian",
        "satbias_angle": fix / "global_satangbias.txt",
        "satinfo": fix / "global_satinfo.txt",
        "convinfo": fix / "global_convinfo.txt",
        "ozinfo": fix / "global_ozinfo.txt",
        "pcpinfo": fix / "global_pcpinfo.txt",
        "errtable": fix / "nam_errtable.r3dv",
        "aeroinfo": fix / "aeroinfo_aod.txt",
        "prepobs_prep.bufrtable": fix / "prepobs_prep.bufrtable",
        "satbias_in": fix / "comgsi_satbias_in",
        "satbias_pc_in": fix / "comgsi_satbias_pc_in",
    }
    coeff_names = {"AerosolCoeff.bin", "CloudCoeff.bin",
                   "Nalli.IRwater.EmisCoeff.bin", "FASTEM6.MWwater.EmisCoeff.bin"}
    coeff_names.update(f"NPOESS.{band}{surface}.EmisCoeff.bin"
                       for band in ("IR", "VIS") for surface in ("ice", "land", "snow"))
    coeff_names.add("NPOESS.VISwater.EmisCoeff.bin")
    # Only active aerosol sensors: no satellite radiances are assimilated.
    for sensor in ("v.modis_terra", "v.modis_aqua"):
        coeff_names.update(f"{sensor}.{kind}Coeff.bin" for kind in ("Spc", "Tau"))
    files.update({name: coeff_dir / name for name in coeff_names})
    if tau_dir is not None:
        for sensor in ('v.modis_terra', 'v.modis_aqua'):
            name = f'{sensor}.TauCoeff.bin'
            files[name] = tau_dir / name
    return files


def render_aeroinfo(text):
    """Complete the 20-channel reader table; retain only channel 4 active.

    DTC ships 19 rows per sensor although read_aerosol uses 20 channels.
    setupaod otherwise leaves ich(20) undefined. Channel 20 is passive.
    """
    lines = text.splitlines()
    for sensor in ('v.modis_terra', 'v.modis_aqua'):
        rows = [line.split() for line in lines if line.split() and line.split()[0] == sensor]
        channels = [int(row[1]) for row in rows]
        if sorted(channels) not in (list(range(1, 20)), list(range(1, 21))):
            raise ValueError(f'Unexpected channel table: {sensor}')
        if [int(row[1]) for row in rows if int(row[2]) > 0] != [4]:
            raise ValueError('Technical test must assimilate channel 4 only')
        if 20 not in channels:
            new = next(row.copy() for row in rows if int(row[1]) == 19)
            new[1], new[2] = '20', '-1'
            lines.append(' ' + ' '.join(new))
    return '\n'.join(lines) + '\n'


def stage(outdir, source, background, coeff_dir, tau_dir, gsi_exe):
    import netCDF4
    files = input_map(source, background, coeff_dir, tau_dir, gsi_exe)
    if gsi_exe is not None:
        files['gsi.x'] = gsi_exe
    missing = [str(p) for p in files.values() if not p.is_file()]
    if missing:
        raise FileNotFoundError("Missing inputs:\n" + "\n".join(missing))
    with netCDF4.Dataset(files["wrf_inout"]) as ds:
        absent = set(SPECIES) - set(ds.variables)
        if absent or len(ds.dimensions["bottom_top"]) != 40:
            raise ValueError(f"Unexpected tutorial background, missing={absent}")
    nml = render_namelist((source / "ush/comgsi_namelist_chem.sh").read_text())
    aeroinfo = render_aeroinfo(files['aeroinfo'].read_text())
    outdir.mkdir(parents=True, exist_ok=False)
    manifest = {name: {"source": str(src.resolve()), "sha256": sha256(src)}
                for name, src in files.items()}
    for name, src in files.items():
        dst = outdir / name
        if name == 'aeroinfo':
            dst.write_text(aeroinfo)
            manifest[name]['staged_sha256'] = sha256(dst)
            manifest[name]['adaptation'] = 'Add passive channel 20 for 20-channel MODIS reader; channel 4 alone active'
        elif name == "wrf_inout":
            shutil.copy2(src, dst)
        else:
            dst.symlink_to(src.resolve())
    (outdir / "gsiparm.anl").write_text(nml)
    manifest["gsiparm.anl"] = {"sha256": sha256(outdir / "gsiparm.anl")}
    (outdir / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest
