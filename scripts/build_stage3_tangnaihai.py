"""Assemble the terrestrial contribution scenario on the full old-site routing network."""

import argparse
import json
import os
import shutil
from collections import defaultdict
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd
from osgeo import gdal, ogr

from ecologyhydro.stage3.crop_management import write_crop_management
from ecologyhydro.stage3.domain import basin_inputs
from ecologyhydro.stage3.irrigation import configure as configure_irrigation

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"
PILOT = DATA / "stage3/tangnaihai"
REFERENCE = ROOT / "data/Preprocessed/stage3/editor_template"


def write_weather(folder, stations):
    source = DATA / "climate/swat"
    names = sorted(stations)
    for suffix in ("pcp", "tmp", "slr", "hmd", "wnd"):
        files = [f"{s}.{suffix}" for s in names]
        (folder / f"{suffix}.cli").write_text("\n".join(["AgERA5", "filename", *files]) + "\n")
        for filename in files:
            # SWAT reads these series; run_model isolates its working copies.
            os.link(source / filename, folder / filename)
    lines = (source / "weather-sta.cli").read_text().splitlines()
    selected = [line for line in lines[2:] if line.split()[0] in stations]
    if len(selected) != len(names):
        raise ValueError("Missing weather station")
    (folder / "weather-sta.cli").write_text("\n".join(lines[:2] + selected) + "\n")
    lines = (source / "weather-wgn.cli").read_text().splitlines()
    blocks = [lines[0]]
    for i in range(1, len(lines), 14):
        if lines[i].split()[0] in stations:
            blocks.extend(lines[i : i + 14])
    if len(blocks) != 1 + 14 * len(names):
        raise ValueError("Invalid WGN station blocks")
    (folder / "weather-wgn.cli").write_text("\n".join(blocks) + "\n")


def monthly_release(name, fractions):
    rows = [
        "",
        "name conds alts acts",
        f"{name} 24 12 12",
        "var obj obj_num lim_var lim_op lim_const " + " ".join(f"a{i}" for i in fractions.index),
    ]
    for month, fraction in fractions.items():
        mark = ["-"] * 12
        mark[month - 1] = "="
        rows.append(f"month res 0 null - {month} " + " ".join(mark))
        mark[month - 1] = ">"
        rows.append(f"vol res 0 pvol * {fraction:.7f} " + " ".join(mark))
    rows.append("act_typ obj obj_num name option const const2 fp outcome")
    for month, fraction in fractions.items():
        mark = ["n"] * 12
        mark[month - 1] = "y"
        rows.append(f"release res 0 spill days 15 {fraction:.7f} pvol " + " ".join(mark))
    return rows


def add_source_lakes(project, summary):
    folder = project / "TxtInOut"
    cross = pd.read_csv(DATA / "stage3/hydrolakes_candidates.csv")
    local = pd.read_csv(DATA / "stage3/tangnaihai/lake_connections.csv").set_index("lake_id")
    reaches = pd.read_csv(project / "channels.csv").set_index("link")
    upstream = int(local.loc[155, "largest_d8_exit_link"])
    downstream = int(local.loc[152, "largest_d8_exit_link"])
    while upstream != downstream:
        upstream = int(reaches.loc[upstream, "downstream"])
        if upstream < 0:
            raise ValueError("Gyaring does not drain to Ngoring on this network")
    files = {
        "reservoir.con": [
            "id name gis_id area lat lon elev res wst cst ovfl rule out_tot "
            "obj_typ obj_id hyd_typ frac"
        ],
        "reservoir.res": ["id name init hydro release sediment nutrients"],
        "hydrology.res": [
            "name yr_op mon_op area_ps vol_ps area_es vol_es k evap_co shp_co1 shp_co2"
        ],
        "initial.res": [
            "name org_min pest path hmet salt",
            "lakeini full_lake null null null null",
        ],
        "sediment.res": ["name sed_amt d50 carbon bd sed_stl stl_vel", "lakesed 1 10 0 0 1 1"],
        "nutrients.res": [
            "name mid_start mid_end mid_n_stl n_stl mid_p_stl p_stl nsolr psolr "
            "theta_n theta_p n_min_stl p_min_stl",
            "lakenut 5 10 5.5 5.5 10 10 1 1 1 1 .1 .01",
        ],
    }
    lines = (folder / "chandeg.con").read_text().splitlines()
    lake_area = 0.0
    objects = [(155, 1385, local.loc[155], None), (152, 1377, local.loc[152], None)]
    rules = []
    if summary.get("domain") == "basin":
        gauges = pd.read_csv(project / "station_outputs.csv").set_index("station")
        storage = pd.read_csv(
            DATA / "stage3/basin/reservoir_storage_monthly.csv", parse_dates=["month_end"]
        )
        for lid, hid, name in [(105, 1358, "龙羊峡"), (116, 1363, "刘家峡")]:
            site = gauges.loc[name + "出库"]
            history = storage[
                storage.station.eq(name + "蓄水量") & (storage.month_end.dt.year <= 2019)
            ]
            targets = history.groupby(history.month_end.dt.month).month_end_storage_m3.median()
            if set(targets.dropna().index) != set(range(1, 13)):
                raise ValueError("Incomplete reservoir target months")
            geom = cross[(cross.lake_id == lid) & (cross.Hylak_id == hid)].iloc[0]
            if abs(site.source_lon - geom.Pour_long) + abs(site.source_lat - geom.Pour_lat) > 0.05:
                raise ValueError("Reservoir outlet geographic mismatch")
            objects.append(
                (
                    lid,
                    hid,
                    dict(
                        largest_d8_exit_link=site.candidate_taudem_link,
                        area_km2=geom.local_area_km2,
                    ),
                    targets,
                )
            )
    for i, (lid, hid, location, targets) in enumerate(objects, 1):
        p = cross[(cross.lake_id == lid) & (cross.Hylak_id == hid)].iloc[0]
        if targets is None and (
            not 0.9 <= p.area_ratio <= 1.1
            or p.distance_m > 3000
            or local.loc[lid, "candidate_outlets"] != 1
        ):
            raise ValueError("Source lake geometry or outlet mismatch")
        link = location["largest_d8_exit_link"]
        sid = int(reaches.loc[link, "swat_channel_id"])
        fields = lines[sid + 1].split()
        if fields[12:14] != ["1", "sdc"]:
            raise ValueError("Source lake needs one downstream channel")
        target = fields[14]
        fields[13:15] = ["res", str(i)]
        lines[sid + 1] = " ".join(fields)
        area = location["area_km2"] * 100
        volume = p.Vol_total * 100  # million cubic metres -> hectare metres
        lake_area += area / 100
        files["reservoir.con"].append(
            f"{i} lake{lid} {lid} {area} {p.Pour_lat} {p.Pour_long} "
            f"{fields[6]} {i} {fields[8]} 0 0 0 1 sdc {target} tot 1"
        )
        rule = "lake_excess"
        if targets is not None:
            rule = f"target{lid}"
            fractions = targets / (volume * 10000)
            if fractions.max() > 1.15 or fractions.min() <= 0:
                raise ValueError("Observed target outside modeled reservoir range")
            rules.extend(monthly_release(rule, fractions))
        files["reservoir.res"].append(f"{i} lake{lid} lakeini hy{lid} {rule} lakesed lakenut")
        # In 62.0.1 res_initial.f90 gives A(Vp) = psa**0.9 in this branch.
        # Invert only the engine shape input. The connection retains the mapped area.
        psa = area ** (1 / 0.9)
        files["hydrology.res"].append(
            f"hy{lid} 1 1 {psa} {volume} {psa * 1.15} {volume * 1.15} 0 .6 0 0"
        )
    for name, rows in files.items():
        (folder / name).write_text("\n".join(["Source lake storage scenario", *rows]) + "\n")
    (folder / "res_rel.dtl").write_text(
        "Natural storage sensitivity: excess above principal volume released over 15 days\n"
        f"{1 + len(objects) - 2}\n\n"
        "name conds alts acts\nlake_excess 1 1 1\n"
        "var obj obj_num lim_var lim_op lim_const alt1\nvol res 0 pvol * 1 >\n"
        "act_typ obj obj_num name option const const2 fp outcome\n"
        "release res 0 spill days 15 1 pvol y\n" + "\n".join(rules) + "\n"
    )
    (folder / "chandeg.con").write_text("\n".join(lines) + "\n")
    path = folder / "om_water.ini"
    fields = path.read_text().splitlines()[2].split()
    fields[:2] = ["full_lake", "1"]
    with path.open("a") as stream:
        stream.write("\n" + " ".join(fields) + "\n")
    path = folder / "object.cnt"
    lines = path.read_text().splitlines()
    fields = lines[2].split()
    fields[2] = str(float(fields[2]) + lake_area * 100)
    fields[3], fields[10] = str(int(fields[3]) + len(objects)), str(len(objects))
    lines[2] = " ".join(fields)
    path.write_text("\n".join(lines) + "\n")
    path = folder / "file.cio"
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        fields = line.split()
        if fields[0] == "connect":
            fields[8] = "reservoir.con"
            lines[i] = " ".join(fields)
        elif fields[0] == "reservoir":
            fields[1:6] = [
                "initial.res",
                "reservoir.res",
                "hydrology.res",
                "sediment.res",
                "nutrients.res",
            ]
            lines[i] = " ".join(fields)
    path.write_text("\n".join(lines) + "\n")
    path = folder / "print.prt"
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.split()[:1] == ["reservoir"]:
            lines[i] = "reservoir n n y n"
    path.write_text("\n".join(lines) + "\n")
    summary.update(
        lake_area_km2=lake_area,
        reservoirs=len(objects),
        reservoir_ids=[o[0] for o in objects],
        unrepresented_km2=summary["excluded_km2"] - lake_area,
    )


def width_scenario(project, routes, mode):
    """Diagnostic widths in metres. Apply only to the connected main stem."""
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    # Table 1, https://www.geog.com.cn/EN/abstract/article/0375-5444/51508
    # Main-channel range midpoints are proxies for bankfull width. Use Aishan
    # as the nearest retained break to Taochengpu. The upstream cap is a trial.
    sections = [("高村", 1650), ("艾山", 1050), ("利津", 550)]
    start = "小浪底"
    if mode == "mainstem":
        start = "兰州"
        sections.insert(0, ("小浪底", 1650))
    link = int(sites.at[start, "candidate_taudem_link"])
    widths = {}
    for station, width in sections:
        end = int(sites.at[station, "candidate_taudem_link"])
        while link != end:
            link = int(routes.at[link, "downstream_link"])
            if link < 0 or link in widths:
                raise ValueError(f"Disconnected main stem before {station}")
            widths[link] = width
    return widths


def build(
    project,
    source_lakes=False,
    basin=False,
    irrigation=False,
    channel_k=None,
    width_mode="default",
    *,
    mainstem_rates=None,
):
    if width_mode not in {"default", "lower", "mainstem"} or (
        width_mode != "default" and not basin
    ):
        raise ValueError("Width scenarios require the basin network and a valid mode")
    if channel_k is not None and (not np.isfinite(channel_k) or channel_k < 0):
        raise ValueError("Channel conductivity must be finite and nonnegative")
    if irrigation and not basin:
        raise ValueError("Regional irrigation requires the basin network")
    gdal.UseExceptions()
    ogr.UseExceptions()
    project.mkdir(parents=True, exist_ok=False)
    folder = project / "TxtInOut"
    folder.mkdir()
    for path in REFERENCE.iterdir():
        if path.suffix not in {".cli", ".pcp", ".tmp", ".slr", ".wnd", ".hmd"}:
            shutil.copyfile(path, folder / path.name)
    for name in ("plants.plt", "cntable.lum", "ovn_table.lum"):
        shutil.copyfile(DATA / "landcover" / name, folder / name)
    shutil.copyfile(DATA / "soil/soils.sol", folder / "soils.sol")
    if basin:
        routes, ledger, cell = basin_inputs(project, source_lakes=source_lakes)
    else:
        routes = pd.read_csv(PILOT / "pilot_routing.csv").set_index("taudem_link").sort_index()
        ledger = pd.read_csv(PILOT / "candidate_units_5pct.csv")
    channels = {link: i for i, link in enumerate(routes.index, 1)}
    widths = width_scenario(project, routes, width_mode) if width_mode != "default" else {}
    if mainstem_rates is not None:
        if not widths or set(mainstem_rates) != set(widths):
            raise ValueError("Conductivity overrides must match the width scenario reaches")
        if any(not np.isfinite(k) or k < 0 for k in mainstem_rates.values()):
            raise ValueError("Invalid main-stem conductivity")
    classes = (
        pd.read_csv(DATA / "landcover/landcover_lookup.csv")
        .query("product=='fine'")
        .set_index("source_code")
    )
    profiles = pd.read_csv(DATA / "soil/soil_profiles.csv").set_index("soil_id")
    allowed = classes.management_policy.eq("natural")
    if basin:
        allowed |= classes.model_role.eq("terrestrial_hru")
    keep = (
        (ledger.lake_id == 0)
        & ledger.soil.isin(profiles.index)
        & ledger.fine_class.isin(classes[allowed & classes.plant_sequence.notna()].index)
    )
    units = (
        ledger[keep]
        .sort_values(["link", "fine_class", "soil", "slope_band"])
        .reset_index(drop=True)
    )
    units["hru_id"] = units.index + 1
    units["area_ha"] = units.assigned_km2 * 100
    ledger[~keep].to_csv(project / "excluded_surface.csv", index=False)
    total = units.area_ha.sum()
    if not basin:
        weights = pd.read_csv(PILOT / "weather_weights.csv").sort_values(
            ["link", "pixels", "cell_id"], ascending=[True, False, True]
        )
        cell = weights.drop_duplicates("link").set_index("link").cell_id
    stations = pd.read_csv(DATA / "climate/stations.csv").set_index("cell_id")
    write_weather(folder, set(stations.loc[cell, "station"]))
    terrain = DATA / "terrain"
    if basin:
        elevation = cell.map(stations.elevation_m)
        # Representative gradients at 2.5, 10 and 20 degrees in the compact basin model.
        band_slopes = np.tan(np.radians([2.5, 10, 20]))
    else:
        mask = gdal.Open(str(terrain / "tangnaihai_catchment.tif")).ReadAsArray() == 1
        sub = gdal.Open(str(terrain / "subcatchments.tif")).ReadAsArray()[mask]
        slope = gdal.Open(str(terrain / "slope_degrees.tif")).ReadAsArray()[mask]
        dem = gdal.Open(str(terrain / "dem_300m.tif")).ReadAsArray()[mask]
        averages = pd.DataFrame(
            dict(
                link=sub,
                band=np.digitize(slope, [5, 15]),
                gradient=np.tan(np.radians(slope)),
                elev=dem,
            )
        )
        slopes = averages.groupby(["link", "band"]).gradient.mean()
        elevation = averages.groupby("link").elev.mean()
    river_ds = ogr.Open(str(terrain / "channels.gpkg"))
    river = {f["LINKNO"]: f.items() for f in river_ds.GetLayer() if f["LINKNO"] in channels}
    tables = defaultdict(list)

    def row(name, *values):
        tables[name].append(" ".join(map(str, values)))

    def conn(filename, i, name, link, area, outputs):
        st = stations.loc[cell[link]]
        row(
            filename,
            i,
            name,
            link,
            f"{area:.8f}",
            st.latitude,
            st.longitude,
            elevation[link],
            i,
            st.station,
            0,
            0,
            0,
            len(outputs),
            *[" ".join(map(str, o)) for o in outputs],
        )

    @cache
    def template(name, line=2):
        return (REFERENCE / name).read_text().splitlines()[line].split()

    for code in sorted(units.fine_class.unique()):
        lu = classes.loc[code]
        row("plant.ini", f"p{code}", 1, 1)
        row("plant.ini", lu.plant_sequence, "y", 2, 2000, 0, 0, 1, 10000)
        row(
            "landuse.lum",
            f"lu{code}",
            "null",
            f"p{code}",
            "null",
            lu.cn2_template,
            "up_down_slope",
            "null",
            "null",
            lu.ovn_template,
            *["null"] * 5,
        )
    groups = dict(tuple(units.groupby("link")))
    reaches = []
    # GIS link IDs and the contiguous SWAT object IDs are distinct.
    for link, r in routes.iterrows():
        i = channels[link]
        ch = river[link]
        drain = ch["DSContArea"] / 1e6
        if basin:
            drain = max(r.upstream_mapped_km2, 0.09)
        elif r.downstream_link < 0:
            drain = mask.sum() * 0.09
        geo = template("hyd-sed-lte.cha").copy()
        slope = float(r.path_slope if basin else ch["Slope"])
        gradient = max(slope, 0.00001)
        geo[:6] = [
            f"c{i}",
            ch["strmOrder"],
            min(1.29 * drain**0.6, widths.get(link, np.inf)),
            0.13 * drain**0.4,
            gradient,
            r.length_m / 1000,
        ]
        if channel_k is not None:
            geo[7] = channel_k
        if mainstem_rates is not None and link in mainstem_rates:
            geo[7] = mainstem_rates[link]
        row("hyd-sed-lte.cha", *geo)
        row("channel-lte.cha", i, f"c{i}", "initcha1", f"c{i}", "null", "nutcha1")
        target = channels.get(r.downstream_link)
        conn(
            "chandeg.con",
            i,
            f"c{i}",
            link,
            drain * 100,
            [("sdc", target, "tot", 1)] if target else [],
        )
        reaches.append(
            dict(
                link=link,
                swat_channel_id=i,
                downstream=r.downstream_link,
                applied_slope=gradient,
                source_slope=slope,
                outlet_slope=ch["Slope"],
                length_m=r.length_m,
                drop_m=r.drop_m if basin else ch["strmDrop"],
                original_width_m=1.29 * drain**0.6,
                applied_width_m=geo[2],
                applied_k_mm_h=float(geo[7]),
            )
        )
        if link not in groups:
            continue
        group = groups[link]
        area = group.area_ha.sum()
        j = len(tables["rout_unit.rtu"]) + 1
        aqu = len(tables["aquifer.aqu"]) + 1
        conn(
            "rout_unit.con", j, f"r{j}", link, area, [("sdc", i, "tot", 1), ("aqu", aqu, "rhg", 1)]
        )
        row("rout_unit.rtu", j, f"r{j}", f"r{j}", "null", "topo_r", "fld10")
        for k in range(2):
            aid = aqu + k
            row("aquifer.aqu", aid, f"a{aid}", *template("aquifer.aqu", 2 + k)[2:])
            outputs = [("sdc", i, "tot", 1)]
            if k == 0:
                outputs.append(("aqu", aid + 1, "rhg", 1))
            conn("aquifer.con", aid, f"a{aid}", link, area, outputs)
            row("aqu_catunit.ele", aid, f"a{aid}", "aqu", aid, area / total, 0, 0)
        first, last = int(group.hru_id.min()), int(group.hru_id.max())
        elements = [first] if first == last else [first, -last]
        row("rout_unit.def", j, f"r{j}", len(elements), *elements)
        row("ls_unit.def", j, f"r{j}", area, len(elements), *elements)
        for u in group.itertuples():
            idx = u.hru_id
            conn("hru.con", idx, f"h{idx}", link, u.area_ha, [])
            fraction = u.area_ha / area
            row("rout_unit.ele", idx, f"h{idx}", "hru", idx, fraction, 0)
            row("ls_unit.ele", idx, f"h{idx}", "hru", idx, u.area_ha / total, fraction, 0)
            grad = band_slopes[u.slope_band] if basin else slopes.loc[(link, u.slope_band)]
            length = np.select(
                [grad < 0.01, grad < 0.03, grad < 0.05, grad < 0.08], [121, 90, 60, 30], default=10
            )
            row("topography.hyd", f"t{idx}", grad, length, length, 121, 0)
            row(
                "hru-data.hru",
                idx,
                f"h{idx}",
                f"t{idx}",
                "hyd1",
                profiles.loc[u.soil, "soil_name"],
                f"lu{u.fine_class}",
                "soilplant1",
                "null",
                "snow001",
                "null",
            )
    row("topography.hyd", "topo_r", *template("topography.hyd")[1:])
    cnt = template("object.cnt")
    counts = [len(tables[k]) for k in ("hru.con", "rout_unit.con", "aquifer.con", "chandeg.con")]
    cnt[:5] = ["YellowRiver" if basin else "TangnaihaiLand", total, total, sum(counts), counts[0]]
    cnt[6], cnt[8], cnt[17] = counts[1:]
    row("object.cnt", *cnt)
    for name, lines in tables.items():
        header = (REFERENCE / name).read_text().splitlines()[:2]
        if name == "ls_unit.def":
            header = [header[0], str(len(lines)), (REFERENCE / name).read_text().splitlines()[2]]
        (folder / name).write_text("\n".join([*header, *lines]) + "\n", encoding="ascii")
    prt = (folder / "print.prt").read_text().splitlines()
    for i in range(10, len(prt)):
        fields = prt[i].split()
        if len(fields) == 5:
            fields[1:] = ["n", "n", "y" if fields[0] in {"basin_wb", "channel_sd"} else "n", "n"]
            prt[i] = " ".join(fields)
    (folder / "print.prt").write_text("\n".join(prt) + "\n")
    pd.DataFrame(reaches).to_csv(project / "channels.csv", index=False)
    units.to_csv(project / "units.csv", index=False)
    summary = dict(
        domain_km2=ledger.assigned_km2.sum(),
        terrestrial_km2=total / 100,
        excluded_km2=ledger.loc[~keep, "assigned_km2"].sum(),
        counts=counts,
        domain="basin" if basin else "tangnaihai",
        channel_conductivity_mm_h=channel_k,
        width_mode=width_mode,
        slope_method="main_path_drop_over_length" if basin else "original_link",
    )
    if basin:
        write_crop_management(folder, units, classes, cell, stations)
    if mainstem_rates is not None:
        summary["mainstem_k_overrides"] = len(mainstem_rates)
    else:
        summary["outlet"] = channels[routes.index[routes.downstream_link < 0].item()]
    if source_lakes:
        add_source_lakes(project, summary)
    if irrigation:
        configure_irrigation(project)
        summary["irrigation"] = "regional_agricultural_demand_sensitivity"
    (project / "scenario.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--source-lakes", action="store_true")
    parser.add_argument("--basin", action="store_true", help="Build the compact basin network")
    parser.add_argument("--irrigation", action="store_true")
    parser.add_argument("--channel-k", type=float, help="Channel bed conductivity in mm/h")
    parser.add_argument("--width-mode", choices=["default", "lower", "mainstem"], default="default")
    args = parser.parse_args()
    build(
        args.project,
        args.source_lakes,
        args.basin,
        args.irrigation,
        args.channel_k,
        args.width_mode,
    )
