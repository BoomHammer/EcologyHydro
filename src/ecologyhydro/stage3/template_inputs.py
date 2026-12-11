"""Assemble grassland, soil, terrain and weather inputs for subcatchment 3723."""

import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from osgeo import gdal, osr

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "data/Preprocessed"
REFERENCE = ROOT / "project/reference/ames_62_0_1/prepared"
LINK = 3723


def build(folder, end):
    gdal.UseExceptions()
    terrain = DATA / "terrain"
    sub = gdal.Open(str(terrain / "subcatchments.tif"))
    rr, cc = np.where(
        (sub.ReadAsArray() == LINK)
        & (gdal.Open(str(terrain / "tangnaihai_catchment.tif")).ReadAsArray() == 1)
    )
    gt = sub.GetGeoTransform()
    src = sub.GetSpatialRef()
    target = osr.SpatialReference()
    target.ImportFromEPSG(4326)
    target.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(src, target)
    window = (int(cc.min()), int(rr.min()), int(np.ptp(cc)) + 1, int(np.ptp(rr)) + 1)

    def sample(name):
        return gdal.Open(str(DATA / name)).ReadAsArray(*window)[rr - window[1], cc - window[0]]

    ledger = pd.read_csv(DATA / "stage3/tangnaihai/candidate_units_5pct.csv")
    units = ledger[ledger.link == LINK].copy().reset_index(drop=True)
    soil = sample("soil/soil_mapping_units.tif")
    slope = sample("terrain/slope_degrees.tif")
    climate = sample("climate/climate_cells_300m.tif")
    elevation = sample("terrain/dem_300m.tif")
    fine = gdal.Open(str(DATA / "landcover/fine_fractions_300m.tif"))
    if not np.isclose(units.assigned_km2.sum(), len(rr) * abs(gt[1] * gt[5]) / 1e6):
        raise ValueError("Selected units do not cover subcatchment")
    classes = (
        pd.read_csv(DATA / "landcover/landcover_lookup.csv")
        .query("product == 'fine'")
        .set_index("source_code")
    )
    for path in REFERENCE.iterdir():
        if path.suffix not in {".tem", ".pcp"}:
            shutil.copyfile(path, folder / path.name)
    for name in ("plants.plt", "ovn_table.lum", "cntable.lum"):
        shutil.copyfile(DATA / "landcover" / name, folder / name)
    shutil.copyfile(DATA / "soil/soils.sol", folder / "soils.sol")

    def table(name, lines):
        header = (folder / name).read_text().splitlines()[:2]
        (folder / name).write_text("\n".join([*header, *lines]) + "\n", encoding="ascii")

    con, hrus, topo, plants, land, weather = [], [], [], [], [], set()
    for code in sorted(units.fine_class.unique()):
        cover = classes.loc[code]
        if cover.management_policy != "natural" or pd.isna(cover.plant_sequence):
            raise ValueError("Land debugging domain requires naturally vegetated classes")
        plants += [f"comm{code} 1 1", f"{cover.plant_sequence} y 2 2000 0 0 1 10000"]
        land.append(
            f"lu{code} null comm{code} null {cover.cn2_template} up_down_slope "
            f"null null {cover.ovn_template} null null null null null"
        )
    for idx, unit in enumerate(units.itertuples(), 1):
        weights = fine.GetRasterBand(unit.fine_class).ReadAsArray(*window)[
            rr - window[1], cc - window[0]
        ]
        weights *= (soil == unit.soil) & (np.digitize(slope, [5, 15]) == unit.slope_band)
        mean_r, mean_c = np.average(rr, weights=weights), np.average(cc, weights=weights)
        lon, lat, _ = transform.TransformPoint(
            gt[0] + (mean_c + 0.5) * gt[1], gt[3] + (mean_r + 0.5) * gt[5]
        )
        pos = np.argmin(np.where(weights > 0, (rr - mean_r) ** 2 + (cc - mean_c) ** 2, np.inf))
        station = f"ag{climate[pos]:05d}"
        weather.add(station)
        elev = np.average(elevation, weights=weights)
        gradient = np.average(np.tan(np.radians(slope)), weights=weights)
        con.append(
            f"{idx} h{idx} {LINK} {unit.assigned_km2 * 100:.7f} {lat:.5f} {lon:.5f} "
            f"{elev:.2f} {idx} {station} 0 0 0 0"
        )
        hrus.append(
            f"{idx} h{idx} top{idx} hyd0001 HW{unit.soil} lu{unit.fine_class} "
            "soilplant1 null snow001 null"
        )
        topo.append(f"top{idx} {gradient:.6f} 60 60 100 1")
    for name, lines in [
        ("hru.con", con),
        ("hru-data.hru", hrus),
        ("topography.hyd", topo),
        ("plant.ini", plants),
        ("landuse.lum", land),
    ]:
        table(name, lines)
    count = len(hrus)
    table(
        "object.cnt",
        [
            f"tangnaihai {units.assigned_km2.sum() * 100} "
            f"{units.assigned_km2.sum() * 100} {count} {count} " + "0 " * 16
        ],
    )
    table("time.sim", [f"0 2011 0 {end} 0"])
    table(
        "ls_unit.ele",
        [
            f"{i} h{i} hru {i} {area / units.assigned_km2.sum():.10f} 0"
            for i, area in enumerate(units.assigned_km2, 1)
        ],
    )
    prt = (folder / "print.prt").read_text().splitlines()
    prt[2] = f"0 0 2011 0 {end} 1"
    prt[8] = "n n n n"
    (folder / "print.prt").write_text("\n".join(prt) + "\n")
    cio = (folder / "file.cio").read_text().splitlines()
    for i, line in enumerate(cio):
        fields = line.split()
        if fields[0] == "climate":
            cio[i] = (
                "climate weather-sta.cli weather-wgn.cli null pcp.cli tmp.cli "
                "slr.cli hmd.cli wnd.cli null"
            )
        if fields[0] in {"decision_table", "ops", "structural"}:
            cio[i] = " ".join([fields[0], *(["null"] * (len(fields) - 1))])
        if fields[0] == "lum":
            cio[i] = line.replace("management.sch", "null")
    (folder / "file.cio").write_text("\n".join(cio) + "\n")
    source = DATA / "climate/swat"
    for ext in ("pcp", "tmp", "slr", "hmd", "wnd"):
        names = [f"{s}.{ext}" for s in sorted(weather)]
        table_path = folder / f"{ext}.cli"
        table_path.write_text("\n".join(["AgERA5 files", "filename", *names]) + "\n")
        for name in names:
            shutil.copyfile(source / name, folder / name)
    stations = (source / "weather-sta.cli").read_text().splitlines()
    (folder / "weather-sta.cli").write_text(
        "\n".join(stations[:2] + [s for s in stations[2:] if s.split()[0] in weather]) + "\n"
    )
    wgn = (source / "weather-wgn.cli").read_text().splitlines()
    blocks = [wgn[0]]
    for i in range(1, len(wgn), 14):
        if wgn[i].split()[0] in weather:
            blocks.extend(wgn[i : i + 14])
    (folder / "weather-wgn.cli").write_text("\n".join(blocks) + "\n")
    return count
