"""Build the routed, grassland-only subcatchment 3723 project with the installed Editor."""

import argparse
import ast
import json
import shutil
import sqlite3
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from osgeo import gdal, ogr, osr

from ecologyhydro.stage3.template_inputs import DATA, LINK, ROOT, build


def make_project(folder):
    folder.mkdir(parents=True, exist_ok=False)
    weather = folder / "weather"
    with TemporaryDirectory(dir=folder) as tmp:
        inputs = Path(tmp)
        build(inputs, 2024)
        hru = pd.read_csv(inputs / "hru.con", sep=r"\s+", skiprows=1)
        topo = pd.read_csv(inputs / "topography.hyd", sep=r"\s+", skiprows=1)
        weather.mkdir()
        for path in inputs.iterdir():
            if path.suffix in {".cli", ".pcp", ".tmp", ".hmd", ".slr", ".wnd"}:
                shutil.copyfile(path, weather / path.name)
    env = json.loads((ROOT / "locks/gis_environment.json").read_text(encoding="utf-8-sig"))
    support = Path(env["editor"]["path"]).parent / "Databases"
    datasets = DATA / "stage3/swatplus_datasets.sqlite"
    shutil.copyfile(support / datasets.name, datasets)
    api = (
        Path(env["editor"]["path"]) / "resources/app.asar.unpacked/static/api_dist/swatplus_api.exe"
    )
    project = folder / "headwater.sqlite"
    shutil.copyfile(support / "QSWATPlusProj.sqlite", project)
    # Use schema definitions supplied with this installation of QSWAT+.
    plugin = Path(env["qswatplus"]["path"]) / "QSWATPlus/DBUtils.py"
    sql = [
        node.value
        for node in ast.walk(ast.parse(plugin.read_text(encoding="utf-8-sig")))
        if isinstance(node, ast.Constant)
        and isinstance(node.value, str)
        and node.value.strip().upper().startswith("CREATE TABLE GIS_")
    ]
    tables = [
        "gis_hrus",
        "gis_lsus",
        "gis_points",
        "gis_channels",
        "gis_subbasins",
        "gis_water",
        "gis_routing",
        "gis_aquifers",
        "gis_deep_aquifers",
    ]
    with sqlite3.connect(project) as db:
        for name in tables:
            stmt = next(s for s in sql if s.strip().split()[2].lower() == name)
            db.execute(f"DROP TABLE IF EXISTS {name}")
            db.execute(stmt)
        db.execute(
            "insert into project_config(id,project_name,gis_type,gis_version,"
            "delineation_done,hrus_done,soil_table,soil_layer_table) "
            "values(1,'Headwater3723','qgis',?,1,1,'soils_sol','soils_sol_layer')",
            (env["qswatplus"]["version"],),
        )

        def insert(name, row):
            db.execute(f"insert into {name} values ({','.join('?' for _ in row)})", row)

        area = float(hru.area.sum())
        lat, lon, elev = [
            float(np.average(hru[k], weights=hru.area)) for k in ["lat", "lon", "elev"]
        ]
        slope = float(np.average(topo.slp, weights=hru.area)) * 100
        ds = ogr.Open(str(DATA / "terrain/channels.gpkg"))
        layer = ds.GetLayer()
        layer.SetAttributeFilter(f"LINKNO={LINK}")
        feature = layer.GetNextFeature()
        ch = feature.items()
        size = ch["DSContArea"] / 1e6
        width, depth = 1.29 * size**0.6, 0.13 * size**0.4
        length = ch["Length"]
        grid = gdal.Open(str(DATA / "terrain/dem_300m.tif"))
        gt = grid.GetGeoTransform()
        elevations = grid.ReadAsArray()
        submask = gdal.Open(str(DATA / "terrain/subcatchments.tif")).ReadAsArray() == LINK
        x, y, _ = feature.GetGeometryRef().GetPoint(0)
        outlet_elev = float(elevations[int((y - gt[3]) / gt[5]), int((x - gt[0]) / gt[1])])
        # This local diagnostic admits runoff from its own polygon only.
        insert(
            "gis_subbasins",
            (
                1,
                area,
                slope,
                length,
                60,
                lat,
                lon,
                elev,
                float(elevations[submask].min()),
                float(elevations[submask].max()),
                0,
            ),
        )
        insert("gis_lsus", (10, 0, 1, 1, area, slope, length, slope, width, depth, lat, lon, elev))
        insert(
            "gis_channels",
            (
                1,
                1,
                size * 100,
                ch["strmOrder"],
                length,
                100 * ch["Slope"],
                width,
                depth,
                outlet_elev,
                outlet_elev + ch["strmDrop"],
                lat,
                lon,
            ),
        )
        target = osr.SpatialReference()
        target.ImportFromEPSG(4326)
        target.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        px, py, _ = osr.CoordinateTransformation(layer.GetSpatialRef(), target).TransformPoint(x, y)
        insert("gis_points", (1, 1, "O", x, y, py, px, outlet_elev))
        insert("gis_aquifers", (11, 1, 1, 1, area, lat, lon, elev))
        insert("gis_deep_aquifers", (1, 1, area, lat, lon, elev))
        units = pd.read_csv(DATA / "stage3/tangnaihai/candidate_units_5pct.csv").query(
            "link == @LINK"
        )
        soils = set(units.soil)
        for i, (unit, con) in enumerate(zip(units.itertuples(), hru.itertuples(), strict=True), 1):
            insert(
                "gis_hrus",
                (
                    i,
                    10,
                    area,
                    area,
                    "rnge",
                    area,
                    f"HW{unit.soil}",
                    float(hru.loc[units.soil.to_numpy() == unit.soil, "area"].sum()),
                    str(unit.slope_band),
                    con.area,
                    100 * float(topo.slp.iloc[i - 1]),
                    con.lat,
                    con.lon,
                    con.elev,
                ),
            )
            insert("gis_routing", (i, "HRU", "tot", 1, "CH", 100))
        for route in [
            (10, "LSU", "tot", 1, "CH"),
            (10, "LSU", "rhg", 11, "AQU"),
            (1, "SUB", "tot", 1, "PT"),
            (1, "CH", "tot", 1, "PT"),
            (1, "PT", "tot", 0, "X"),
            (11, "AQU", "tot", 1, "PT"),
            (11, "AQU", "rhg", 1, "DAQ"),
            (1, "DAQ", "tot", 1, "PT"),
        ]:
            insert("gis_routing", (*route, 100))
        profiles = pd.read_csv(DATA / "soil/soil_profiles.csv")
        profiles = profiles[profiles.soil_id.isin(soils)]
        layers = pd.read_csv(DATA / "soil/soil_layers.csv")
        layers = layers[layers.soil_id.isin(soils)].copy()
        layers["layer_num"] = layers.layer.str[1:].astype(int)
        db.execute(
            "create table soils_sol (id integer primary key, name text unique not null,"
            "hyd_grp text, dp_tot real, anion_excl real, perc_crk real, texture text,"
            "description text)"
        )
        cols = ["soil_id", "soil_name", "hyd_grp", "dp_tot", "anion_excl", "perc_crk", "texture"]
        profiles[cols].rename(columns={"soil_id": "id", "soil_name": "name"}).assign(
            description="HWSD2 stage 2"
        ).to_sql("soils_sol", db, index=False, if_exists="append")
        cols = [
            "soil_id",
            "layer_num",
            "dp",
            "bd",
            "awc",
            "soil_k",
            "carbon",
            "clay",
            "silt",
            "sand",
            "rock",
            "alb",
            "usle_k",
            "ec",
            "caco3",
            "ph",
        ]
        db.execute(
            "create table soils_sol_layer (id integer primary key, soil_id integer "
            "references soils_sol(id), layer_num integer,"
            + ",".join(f"{c} real" for c in cols[2:])
            + ", unique(soil_id,layer_num))"
        )
        layers[cols].assign(id=range(1, len(layers) + 1)).to_sql(
            "soils_sol_layer", db, index=False, if_exists="append"
        )

    def editor(action, *args):
        command = [str(api), action, "--project_db_file", str(project), *map(str, args)]
        log = folder / f"{action}.log"
        with log.open("w", encoding="utf-8") as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)

    editor(
        "setup_project",
        "--datasets_db_file",
        datasets,
        "--project_name",
        "Headwater3723",
        "--editor_version",
        env["editor"]["version"],
        "--copy_datasets_db",
        "n",
    )
    catalog = pd.read_csv(DATA / "climate/stations.csv")
    catalog = catalog[catalog.station.isin(hru.wst)].set_index("station")
    monthly = pd.read_csv(DATA / "climate/wgn_monthly.csv")
    weather_ids = {}
    with sqlite3.connect(project) as db:
        for i, (name, site) in enumerate(catalog.iterrows(), 1):
            weather_ids[name] = i
            db.execute(
                "insert into weather_wgn_cli values(?,?,?,?,?,?)",
                (i, name, site.latitude, site.longitude, site.elevation_m, 9),
            )
            months = monthly[monthly.station == name].drop(columns="station")
            months.insert(0, "weather_wgn_cli_id", i)
            months.to_sql("weather_wgn_cli_mon", db, if_exists="append", index=False)
            files = [f"{name}.{suffix}" for suffix in ("pcp", "tmp", "slr", "hmd", "wnd")]
            db.execute(
                "insert into weather_sta_cli values(?,?,?,?,?,?,?,?,?,?,?,?)",
                (i, name, i, *files, None, None, site.latitude, site.longitude),
            )
            for f in files:
                db.execute(
                    "insert into weather_file(filename,type,lat,lon) values(?,?,?,?)",
                    (f, f[-3:], site.latitude, site.longitude),
                )
        for r in hru.itertuples():
            db.execute("update hru_con set wst_id=? where gis_id=?", (weather_ids[r.wst], r.id))
        for name in ("chandeg_con", "rout_unit_con", "aquifer_con"):
            for obj, lt, ln in db.execute(f"select id,lat,lon from {name}").fetchall():
                near = (catalog.latitude - lt) ** 2 + (
                    (catalog.longitude - ln) * np.cos(np.radians(lt))
                ) ** 2
                db.execute(
                    f"update {name} set wst_id=?,elev=coalesce(elev,?) where id=?",
                    (weather_ids[near.idxmin()], elev, obj),
                )
        db.execute("update time_sim set yrc_start=2011,yrc_end=2024")
        db.execute(
            "update landuse_lum set ov_mann_id=(select id from ovn_table_lum "
            "where name='shortgrass') where name='rnge_lum'"
        )
        db.execute(
            "update project_config set weather_data_dir='weather',weather_data_format='plus', "
            "input_files_dir='TxtInOut'"
        )
        db.execute("update print_prt set nyskip=0,crop_yld='n'")
        db.execute(
            "update print_prt_object set daily=0,monthly=0,avann=0,yearly=name in "
            "('hru_wb','hru_ls','basin_wb','channel_sd','aquifer')"
        )
        if db.execute("pragma foreign_key_check").fetchone():
            raise ValueError("Editor project contains unresolved foreign keys")
    output = folder / "TxtInOut"
    output.mkdir()
    editor("write_files", "--input_files_dir", output)
    return project


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    make_project(parser.parse_args().folder.resolve())
