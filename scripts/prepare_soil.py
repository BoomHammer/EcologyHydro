"""Build traceable SWAT+ soil inputs on the existing terrain grid.

References and policy are recorded in data/DATA_CATALOG.md. Never alters terrain.
Run with the project GDAL environment: python scripts/prepare_soil.py.
"""

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from osgeo import gdal, ogr

ROOT = Path(__file__).resolve().parents[1]
OPTIONS = ["TILED=YES", "COMPRESS=DEFLATE", "NUM_THREADS=4"]
SPECIAL = {"WR": 2, "GG": 3, "IS": 3, "RK": 4, "UR": 5}
PROPERTIES = [
    "COARSE",
    "SAND",
    "SILT",
    "CLAY",
    "BULK",
    "ORG_CARBON",
    "PH_WATER",
    "TCARBON_EQ",
    "ELEC_COND",
]
FIELDS = [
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
gdal.UseExceptions()
ogr.UseExceptions()


def json_write(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_raster(path, values, template, dtype, nodata=0):
    ds = gdal.GetDriverByName("GTiff").Create(
        str(path), template.RasterXSize, template.RasterYSize, 1, dtype, OPTIONS
    )
    ds.SetProjection(template.GetProjection())
    ds.SetGeoTransform(template.GetGeoTransform())
    ds.GetRasterBand(1).SetNoDataValue(nodata)
    ds.GetRasterBand(1).WriteArray(values)
    ds.FlushCache()


def make_grid(cfg, out):
    template = gdal.Open(str(ROOT / cfg["grid"]))
    gt = template.GetGeoTransform()
    nx, ny = template.RasterXSize, template.RasterYSize
    soil = gdal.Warp(
        str(out / "soil_mapping_units.tif"),
        str(ROOT / cfg["raster"]),
        srcSRS="EPSG:4326",
        dstSRS=template.GetProjection(),
        outputBounds=[gt[0], gt[3] + ny * gt[5], gt[0] + nx * gt[1], gt[3]],
        width=nx,
        height=ny,
        resampleAlg="near",
        outputType=gdal.GDT_UInt16,
        dstNodata=0,
        multithread=True,
        warpMemoryLimit=256,
        warpOptions=["NUM_THREADS=4"],
        creationOptions=OPTIONS,
    )
    ids = soil.ReadAsArray()
    valid = template.ReadAsArray() != template.GetRasterBand(1).GetNoDataValue()
    ids[~valid] = 0
    soil.GetRasterBand(1).WriteArray(ids)
    soil.FlushCache()
    soil = None
    return template, ids, valid


def extract_tables(cfg, out, ids, review):
    """Cache only regional source records; verify cache provenance before reuse."""
    wanted = sorted(int(x) for x in np.unique(ids) if x)
    key = {"mdb_sha256": digest(ROOT / cfg["database"]), "hwsd1_ids": wanted}
    stamp = review / "extraction.json"
    names = ["HWSD2_SMU", "HWSD2_LAYERS"]
    if stamp.exists() and json.loads(stamp.read_text()) == key:
        return [pd.read_csv(out / (name.lower() + ".csv")) for name in names]
    sys.path.insert(0, str(ROOT / ".tools/mdb-reader"))
    from access_parser import AccessParser

    database = AccessParser(str(ROOT / cfg["database"]))
    result = []
    for name in names:
        print(f"Extracting {name}; the layer table takes several minutes", flush=True)
        table = pd.DataFrame(database.parse_table(name))
        table = table[table.HWSD1_SMU_ID.isin(wanted)].copy()
        table.to_csv(out / (name.lower() + ".csv"), index=False, encoding="utf-8-sig")
        result.append(table)
    for name in ["HWSD2_SMU_METADATA", "HWSD2_LAYERS_METADATA", "D_ROOT_DEPTH", "D_DRAINAGE"]:
        pd.DataFrame(database.parse_table(name)).to_csv(review / (name + ".csv"), index=False)
    json_write(stamp, key)
    return result


def hydraulic(sand, clay, carbon, bulk, coarse):
    """Saxton/Rawls 2006 retention and Ksat; density and gravel corrections.

    Texture inputs are mass percent, carbon mass percent, coarse volume percent.
    OM is limited to the mineral-soil calibration domain (8%) and flagged outside.
    Returns whole-soil AWC mm/mm and saturated K mm/h, not effective K.
    """
    s, c, om = sand / 100, clay / 100, min(carbon / 0.58, 8)
    wp_t = (
        -0.024 * s
        + 0.487 * c
        + 0.006 * om
        + 0.005 * s * om
        - 0.013 * c * om
        + 0.068 * s * c
        + 0.031
    )
    wp = 1.14 * wp_t - 0.02
    fc_t = (
        -0.251 * s
        + 0.195 * c
        + 0.011 * om
        + 0.006 * s * om
        - 0.027 * c * om
        + 0.452 * s * c
        + 0.299
    )
    fc = fc_t + 1.283 * fc_t**2 - 0.374 * fc_t - 0.015
    delta_t = (
        0.278 * s + 0.034 * c + 0.022 * om - 0.018 * s * om - 0.027 * c * om - 0.584 * s * c + 0.078
    )
    saturation = fc + 1.636 * delta_t - 0.107 - 0.097 * s + 0.043
    porosity = 1 - bulk / 2.65
    fc_density = fc + 0.25 * (porosity - saturation)
    raw_fc = fc_density
    raw_wp = wp
    # Project numerical guard for dense horizons: leave 0.01 drainable porosity.
    wp = min(max(wp, 0.005), porosity - 0.02)
    fc_density = min(max(fc_density, wp + 0.005), porosity - 0.01)
    if not 0 < wp < fc_density < porosity < 1:
        raise ValueError(f"PTF outside physical domain: {wp, fc_density, porosity}")
    lam = (np.log(fc_density) - np.log(wp)) / (np.log(1500) - np.log(33))
    gravel = min(coarse / 100, 0.5)
    gravel_k = (1 - gravel) / (1 - gravel * (1 - 1.5 * bulk / 2.65))
    raw_k = 1930 * (porosity - fc_density) ** (3 - lam) * gravel_k
    k = max(raw_k, 0.01)
    awc = (fc_density - wp) * (1 - coarse / 100)
    return awc, k, wp, fc_density, porosity, raw_fc, raw_k, raw_wp


def erodibility(sand, silt, clay, carbon):
    """SWAT theory 2009 eqs. 4:1.1.5-9, native SWAT K (no SI 0.1317 factor)."""
    sn = 1 - sand / 100
    return (
        (0.2 + 0.3 * np.exp(-0.256 * sand * (1 - silt / 100)))
        * (silt / (clay + silt)) ** 0.3
        * (1 - 0.25 * carbon / (carbon + np.exp(3.72 - 2.95 * carbon)))
        * (1 - 0.7 * sn / (sn + np.exp(-5.51 + 22.9 * sn)))
    )


def hydrologic_group(layers, depth, drainage):
    """NRCS 2009 thresholds, explicit project assumptions for missing water table."""
    if depth < 500 or drainage in {"P", "VP"}:
        return "D"
    shallow_rule = depth <= 1000 or drainage == "I"
    limit = 500 if shallow_rule else 1000
    k = min(r["soil_k"] for r in layers if r["top_mm"] < limit)
    thresholds = (144, 36, 3.6) if shallow_rule else (36, 14.4, 1.44)
    return (
        "A"
        if k > thresholds[0]
        else "B"
        if k > thresholds[1]
        else "C"
        if k > thresholds[2]
        else "D"
    )


def build_profiles(smu, source, cfg):
    # Largest area component; deterministic tie-break by sequence, never average textures first.
    components = source[["HWSD2_SMU_ID", "SEQUENCE", "SHARE"]].drop_duplicates()
    chosen = components.sort_values(["SHARE", "SEQUENCE"], ascending=[False, True])
    chosen = chosen.drop_duplicates("HWSD2_SMU_ID")
    selected = source.merge(chosen[["HWSD2_SMU_ID", "SEQUENCE"]], validate="many_to_one")
    selected = selected.sort_values(["HWSD2_SMU_ID", "TOPDEP"])
    lookup, profiles, output_layers = [], [], []
    for row in smu.sort_values("HWSD1_SMU_ID").itertuples():
        unit = int(row.HWSD1_SMU_ID)
        part = selected[selected.HWSD2_SMU_ID == row.HWSD2_SMU_ID].copy()
        if part.empty:
            raise ValueError(f"No layer records for unit {unit}")
        top = part.iloc[0]
        base = {
            "soil_id": unit,
            "hwsd2_id": int(row.HWSD2_SMU_ID),
            "sequence": int(top.SEQUENCE),
            "share_pct": float(top.SHARE),
            "wrb2": top.WRB2,
            "fao90": top.FAO90,
        }
        if top.FAO90 in SPECIAL:
            lookup.append(
                {
                    **base,
                    "soil_name": "",
                    "status_code": SPECIAL[top.FAO90],
                    "method": "nonsoil_separate_HRU_or_water_object",
                }
            )
            continue
        proxy = top.FAO90 in {"DS", "ST", "FP"}
        # These explicitly coded miscellaneous units have no measured profile.
        # Use regional same-WRB, same-depth medians only as flagged initial estimates.
        if proxy:
            part = part.astype(dict.fromkeys(PROPERTIES, float))
            for idx, layer in part.iterrows():
                donor = selected[
                    (selected.WRB2 == top.WRB2)
                    & (selected.LAYER == layer.LAYER)
                    & (selected.BULK > 0)
                ]
                if donor.empty:
                    raise ValueError(f"No same-WRB donors for {unit}/{layer.LAYER}")
                for field in PROPERTIES:
                    values = donor.loc[donor[field] >= 0, field]
                    if values.empty:
                        raise ValueError(f"No donor values for {unit}/{field}")
                    part.loc[idx, field] = values.median()
        invalid = (part.BULK <= 0) | part.BULK.isna()
        if invalid.any():
            first = np.flatnonzero(invalid.to_numpy())[0]
            if first == 0 or not invalid.iloc[first:].all():
                raise ValueError(f"Unexpected gaps within profile {unit}")
            part = part.iloc[:first].copy()
        root_class = int(top.ROOT_DEPTH) if pd.notna(top.ROOT_DEPTH) else int(row.ROOT_DEPTH)
        class_limit = {1: 2000, 2: 1000, 3: 500, 4: 100}[root_class]
        depth = min(float(part.BOTDEP.max()) * 10, class_limit)
        name = f"HW{unit}"
        layers = []
        for layer in part.itertuples():
            if depth <= layer.TOPDEP * 10:
                continue
            if any(not np.isfinite(getattr(layer, f)) or getattr(layer, f) < 0 for f in PROPERTIES):
                raise ValueError(f"Unexpected missing property at {unit}/{layer.LAYER}")
            texture_sum = layer.SAND + layer.SILT + layer.CLAY
            sand, silt, clay = (
                getattr(layer, f) / texture_sum * 100 for f in ["SAND", "SILT", "CLAY"]
            )
            awc, k, wp, fc, porosity, raw_fc, raw_k, raw_wp = hydraulic(
                sand, clay, layer.ORG_CARBON, layer.BULK, layer.COARSE
            )
            flags = []
            if proxy:
                flags.append("regional_WRB_layer_median")
            if layer.ORG_CARBON / 0.58 > 8:
                flags.append("PTF_OM_capped_8pct")
            if layer.COARSE > 50:
                flags.append("PTF_K_gravel_capped_50pct")
            if texture_sum != 100:
                flags.append("texture_normalized")
            if raw_fc != fc:
                flags.append("PTF_FC_porosity_guard")
            if raw_wp != wp:
                flags.append("PTF_WP_porosity_guard")
            if raw_k < 0.01:
                flags.append("K_floor_0.01")
            if 0.004 * clay * layer.BULK + awc >= porosity:
                flags.append("SWAT_internal_FC_adjustment")
            v = layer.COARSE / 100
            rock = 100 * v * 2.65 / (v * 2.65 + (1 - v) * layer.BULK)
            result = {
                "soil_id": unit,
                "soil_name": name,
                "layer": layer.LAYER,
                "top_mm": layer.TOPDEP * 10,
                "dp": min(layer.BOTDEP * 10, depth),
                "bd": layer.BULK,
                "awc": awc,
                "soil_k": k,
                "carbon": layer.ORG_CARBON,
                "clay": clay,
                "silt": silt,
                "sand": sand,
                "rock": rock,
                "alb": cfg["moist_albedo"],
                "usle_k": erodibility(sand, silt, clay, layer.ORG_CARBON),
                "ec": layer.ELEC_COND,
                "caco3": layer.TCARBON_EQ,
                "ph": layer.PH_WATER,
                "coarse_volume_pct": layer.COARSE,
                "ptf_wp": wp,
                "ptf_fc": fc,
                "porosity": porosity,
                "ptf_fc_before_guard": raw_fc,
                "ptf_wp_before_guard": raw_wp,
                "ksat_before_floor": raw_k,
                "flags": ";".join(flags),
            }
            layers.append(result)
        drainage = top.DRAINAGE if pd.notna(top.DRAINAGE) else row.DRAINAGE
        if pd.isna(drainage):
            drainage = "unknown"
        group = hydrologic_group(layers, depth, drainage)
        profiles.append(
            {
                **base,
                "soil_name": name,
                "nly": len(layers),
                "hyd_grp": group,
                "dp_tot": depth,
                "anion_excl": cfg["anion_excl"],
                "perc_crk": cfg["perc_crk"],
                "texture": str(top.WRB2),
                "drainage": drainage,
                "root_depth_class": root_class,
                "smu_awc_mm_per_m_reference_only": row.AWC,
                "method": "regional_proxy" if proxy else "HWSD_dominant_SaxtonRawls",
                "hsg_assumption": (
                    "root_depth_as_restriction;P_VP_undrained_D;I_water60to100;others_water_gt100"
                ),
            }
        )
        output_layers.extend(layers)
        lookup.append(
            {
                **base,
                "soil_name": name,
                "status_code": 6 if proxy else 1,
                "method": "regional_proxy" if proxy else "dominant_component",
            }
        )
    return pd.DataFrame(lookup), pd.DataFrame(profiles), pd.DataFrame(output_layers)


def write_soils(path, profiles, layers):
    with path.open("w", encoding="ascii") as stream:
        stream.write("Yellow River HWSD soil inputs; see data/DATA_CATALOG.md\n")
        stream.write(
            "name nly hyd_grp dp_tot anion_excl perc_crk texture " + " ".join(FIELDS) + "\n"
        )
        for row in profiles.itertuples():
            stream.write(
                f"{row.soil_name} {row.nly} {row.hyd_grp} {row.dp_tot:.3f} "
                f"{row.anion_excl} {row.perc_crk} {row.texture}\n"
            )
            for layer in layers[layers.soil_id == row.soil_id].to_dict("records"):
                stream.write(" ".join(f"{layer[f]:.8f}" for f in FIELDS) + "\n")


def main():
    start = time.monotonic()
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))["soil"]
    out, review = ROOT / cfg["outputs"], ROOT / "project/data_review/soil"
    out.mkdir(parents=True, exist_ok=True)
    review.mkdir(parents=True, exist_ok=True)
    gdal.SetCacheMax(256 * 1024**2)
    gdal.SetConfigOption("GDAL_DATA", str(ROOT / ".venv/Library/share/gdal"))
    template, ids, valid = make_grid(cfg, out)
    smu, layers = extract_tables(cfg, out, ids, review)
    expected = set(np.unique(ids)) - {0}
    if smu.HWSD1_SMU_ID.duplicated().any() or set(smu.HWSD1_SMU_ID) != expected:
        raise ValueError("Raster to HWSD1/HWSD2 crosswalk is not unique and complete")
    lookup, profiles, output_layers = build_profiles(smu, layers, cfg)
    for name, table in [
        ("soil_lookup", lookup),
        ("soil_profiles", profiles),
        ("soil_layers", output_layers),
    ]:
        table.to_csv(out / (name + ".csv"), index=False, encoding="utf-8-sig")
    write_soils(out / "soils.sol", profiles, output_layers)
    status_lookup = np.zeros(65536, np.uint8)
    status_lookup[lookup.soil_id.to_numpy()] = lookup.status_code.to_numpy()
    status = status_lookup[ids]
    status[valid & (ids == 0)] = 7
    write_raster(out / "soil_status.tif", status, template, gdal.GDT_Byte)
    mask = gdal.GetDriverByName("MEM").Create(
        "", template.RasterXSize, template.RasterYSize, 1, gdal.GDT_Byte
    )
    mask.SetGeoTransform(template.GetGeoTransform())
    mask.SetProjection(template.GetProjection())
    vectors = ogr.Open(str(ROOT / "data/Preprocessed/terrain/hydrography.gpkg"))
    gdal.RasterizeLayer(mask, [1], vectors.GetLayerByName("reference_boundary"), burn_values=[1])
    basin = mask.ReadAsArray() == 1
    # Resolve only the tiny zero-code gaps inside the reference basin, locally.
    # Full-domain coastal zero codes stay explicitly marked, not extrapolated.
    fills = []
    gt = template.GetGeoTransform()
    for r, c in zip(*np.where(basin & valid & (ids == 0)), strict=True):
        r0, r1 = max(0, r - 10), min(ids.shape[0], r + 11)
        c0, c1 = max(0, c - 10), min(ids.shape[1], c + 11)
        rr, cc = np.where(ids[r0:r1, c0:c1] > 0)
        if not len(rr):
            raise ValueError(f"No local soil-map donor within 3 km at {r}/{c}")
        rr, cc = rr + r0, cc + c0
        distances = np.hypot((rr - r) * gt[5], (cc - c) * gt[1])
        nearest = distances.argmin()
        if distances[nearest] > 3000:
            raise ValueError("Soil gap exceeds the permitted local fill distance")
        unit = int(ids[rr[nearest], cc[nearest]])
        fills.append(
            {
                "row": int(r),
                "col": int(c),
                "original_id": 0,
                "replacement_id": unit,
                "distance_m": float(distances[nearest]),
                "replacement_status": int(status_lookup[unit]),
            }
        )
    # Apply after all donors have been selected: no chains of imputed donors.
    for fill in fills:
        ids[fill["row"], fill["col"]] = fill["replacement_id"]
        status[fill["row"], fill["col"]] = 8
    write_raster(out / "soil_mapping_units.tif", ids, template, gdal.GDT_UInt16)
    write_raster(out / "soil_status.tif", status, template, gdal.GDT_Byte)
    pd.DataFrame(fills).to_csv(review / "local_gap_fills.csv", index=False)
    pixel_area = abs(template.GetGeoTransform()[1] * template.GetGeoTransform()[5]) / 1e6
    counts = {
        str(int(x)): int(n)
        for x, n in zip(*np.unique(status[basin], return_counts=True), strict=True)
    }
    summary = {
        "grid_shape": ids.shape,
        "source_ids": len(expected),
        "unmatched_nonzero_ids": 0,
        "local_zero_code_fills": len(fills),
        "profiles": len(profiles),
        "layers": len(output_layers),
        "reference_basin_status_pixels": counts,
        "reference_basin_status_km2": {k: n * pixel_area for k, n in counts.items()},
        "hydrologic_groups": profiles.hyd_grp.value_counts().to_dict(),
        "layer_flags": output_layers["flags"].value_counts().to_dict(),
        "ranges": {
            f: [float(output_layers[f].min()), float(output_layers[f].max())] for f in FIELDS
        },
        "seconds": time.monotonic() - start,
    }
    json_write(review / "summary.json", summary)
    json_write(review / "configuration.json", cfg)
    paths = [ROOT / cfg[k] for k in ["raster", "database", "grid"]]
    paths += [
        ROOT / "data/Soil/hwsd.hdr",
        ROOT / "data/Soil/hwsd.blw",
        Path(__file__),
        ROOT / "config.yaml",
    ]
    json_write(
        review / "source_files.json",
        [{"path": str(p.relative_to(ROOT)), "sha256": digest(p)} for p in paths],
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
