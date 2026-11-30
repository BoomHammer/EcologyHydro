"""Align land-cover scenarios and build traceable SWAT+ parameter mappings.

Keeps source identities separate from vegetation proxies and management needs.
No crop calendar, irrigation volume, or greenhouse physics is invented here.
"""

import argparse
import hashlib
import json
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import yaml
from osgeo import gdal, ogr

ROOT = Path(__file__).resolve().parents[1]
OPTIONS = ["TILED=YES", "COMPRESS=DEFLATE", "NUM_THREADS=2"]
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
GROUPS = [
    "Agricultural_Land",
    "Barren",
    "Desert",
    "Forest",
    "Grassland",
    "Ice/Snow",
    "Shrubland",
    "Urban",
    "Wetland",
]
COMMON = {
    "cropland": 1,
    "forest": 2,
    "shrub": 3,
    "grass": 4,
    "water": 5,
    "wetland": 6,
    "bare": 7,
    "snow_ice": 8,
    "urban": 9,
    "moss": 10,
    "ocean": 11,
}
gdal.UseExceptions()
ogr.UseExceptions()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False), encoding="utf-8")


def checksum(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def read_clcd(path):
    """Read the supplied small, value-only classification sheet without modifying it."""
    with ZipFile(path) as archive:
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            tree = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            strings = ["".join(item.itertext()) for item in tree.findall("s:si", NS)]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        rows = []
        for row in sheet.findall(".//s:row", NS)[1:]:
            values = {}
            for cell in row.findall("s:c", NS):
                value = cell.find("s:v", NS)
                if value is None:
                    continue
                text = value.text
                if cell.attrib.get("t") == "s":
                    text = strings[int(text)]
                values[cell.attrib["r"][0]] = text
            if "A" in values:
                rows.append(
                    {
                        "code": int(values["A"]),
                        "class_name": values["B"],
                        "color": values.get("C", ""),
                    }
                )
    result = pd.DataFrame(rows)
    if set(result.code) != set(range(1, 10)) or result.code.duplicated().any():
        raise ValueError("Unexpected CLCD classification table")
    return result


def spec(
    group,
    plants="",
    water="not_applicable",
    management="natural",
    note="",
    model_role="terrestrial_hru",
):
    cn, ovn = {
        "cropland": ("rc_strow_g", "convtill_res"),
        "forest": ("wood_f", "forest_med"),
        "shrub": ("brush_f", "range_sparse"),
        "grass": ("pastg_f", "shortgrass"),
        "bare": ("fal_bare", "fallow_nores"),
        "urban": ("urban", "urban_asphalt"),
        "moss": ("pastg_p", "range_sparse"),
    }.get(group, ("", ""))
    return {
        "common_group": group,
        "common_code": COMMON[group],
        "plant_sequence": plants,
        "water_regime": water,
        "management_policy": management,
        "parameter_note": note,
        "model_role": model_role,
        "cn2_template": cn,
        "ovn_template": ovn,
        "conservation_policy": "up_down_slope_P1_baseline_not_observed",
    }


def fine_spec(code):
    crops = {
        1: "rice",
        2: "lett",
        3: "pepr",
        4: "cotp",
        5: "pmil",
        6: "corn",
        7: "pnut",
        8: "pota",
        9: "cana",
        10: "grsg",
        11: "soyb",
        12: "sunf",
        13: "spot",
        14: "toma",
        15: "wmel",
        16: "wwht;corn",
        17: "corn",
        18: "corn",
        19: "corn",
    }
    if code <= 19:
        water = "flooded" if code == 1 else "irrigated" if code <= 17 else "rainfed"
        note = "database_species_initial_parameters"
        if code in {2, 3, 5, 6, 9, 18}:
            note = "functional_crop_proxy_not_local_cultivar"
        policy = "winter_wheat_summer_maize" if code == 16 else "single_crop_calendar_required"
        if code == 1:
            policy = "paddy_water_balance_and_irrigation_required"
        return spec("cropland", crops[code], water, policy, note)
    if code <= 27:
        plant = {21: "appl", 23: "grap"}.get(code, "orcd")
        return spec(
            "cropland",
            plant,
            "unknown",
            "perennial_orchard_management",
            "orchard_proxy_except_apple_grape",
        ) | {"cn2_template": "woodgr_f", "ovn_template": "shortgrass"}
    cases = {
        28: spec(
            "cropland",
            "toma",
            "protected_unknown",
            "greenhouse_requires_separate_model",
            "tomato_proxy_only_no_roof_or_climate_simulation",
            "protected_cultivation",
        ),
        29: spec("bare"),
        30: spec("bare"),
        31: spec("shrub", "rngb", note="desert_shrub_proxy_sparse_cover_unmeasured"),
        32: spec("forest", "frsd"),
        33: spec("forest", "frst"),
        34: spec("forest", "frse"),
        35: spec("forest", "frst", note="open_forest_shares_generic_plant_no_measured_density"),
        36: spec("grass", "rnge", note="alpine_meadow_generic_grass_proxy"),
        37: spec("grass", "rnge", note="shrubby_grass_generic_grass_proxy"),
        38: spec("grass", "rnge", note="alpine_steppe_generic_grass_proxy"),
        39: spec("grass", "rnge"),
        40: spec(
            "snow_ice", model_role="snow_glacier_special", management="snow_glacier_configuration"
        ),
        41: spec("shrub", "rngb"),
        42: spec("shrub", "rngb", note="evergreen_shrub_generic_proxy"),
        43: spec("urban", model_role="urban_hru", management="impervious_fraction_required"),
        44: spec(
            "grass",
            "past",
            water="unknown",
            management="urban_green_space",
            note="green_space_not_impervious",
        ),
        45: spec("water", model_role="lake_object", management="shared_hydrology_water_objects"),
        46: spec(
            "water", model_role="reservoir_pond_object", management="shared_hydrology_water_objects"
        ),
        47: spec(
            "wetland", "wetn", model_role="wetland_hru", management="wetland_storage_required"
        ),
        48: spec("water", model_role="channel_object", management="shared_hydrology_water_objects"),
    }
    return cases[code]


def generic_spec(group):
    plant = {
        "cropland": "corn",
        "forest": "frst",
        "shrub": "rngb",
        "grass": "rnge",
        "wetland": "wetn",
        "moss": "rnge",
    }.get(group, "")
    if group == "cropland":
        return spec(
            group,
            plant,
            "unknown",
            "crop_mix_and_irrigation_required",
            "corn_is_shared_initial_proxy_not_observed_crop",
        )
    if group in {"water", "ocean"}:
        return spec(
            group,
            model_role="water_object" if group == "water" else "outside_land_model",
            management="shared_hydrology_water_objects",
        )
    if group == "snow_ice":
        return fine_spec(40)
    if group == "urban":
        return fine_spec(43)
    if group == "wetland":
        return fine_spec(47)
    return spec(group, plant, note="generic_plant_proxy")


def make_lookup(cfg):
    fine = pd.read_csv(ROOT / cfg["products"]["fine"]["classification"]).fillna("")
    records = []
    for values in fine.itertuples(index=False, name=None):
        code, l1, l2, l3, l4, cn1, cn2, cn3, cn4 = values
        records.append(
            {
                "product": "fine",
                "source_code": int(code),
                "source_label": "/".join(x for x in [cn1, cn2, cn3, cn4] if x),
                "level1": l1,
                "coarse_code": GROUPS.index(l1) + 1,
                "landuse_name": f"fine_{code:02d}",
                **fine_spec(code),
            }
        )
    for i, group in enumerate(GROUPS, 1):
        common = {
            "Agricultural_Land": "cropland",
            "Barren": "bare",
            "Desert": "bare",
            "Forest": "forest",
            "Grassland": "grass",
            "Ice/Snow": "snow_ice",
            "Shrubland": "shrub",
            "Urban": "urban",
            "Wetland": "wetland",
        }[group]
        row = generic_spec(common)
        if group in {"Wetland", "Urban", "Desert", "Agricultural_Land"}:
            row["parameter_note"] += ";heterogeneous_level1_group_shared_hydrology_mask_required"
        records.append(
            {
                "product": "coarse",
                "source_code": i,
                "source_label": group,
                "level1": group,
                "coarse_code": i,
                "landuse_name": f"coarse_{i:02d}",
                **row,
            }
        )
    classes = {
        "clcd": {
            1: "cropland",
            2: "forest",
            3: "shrub",
            4: "grass",
            5: "water",
            6: "snow_ice",
            7: "bare",
            8: "urban",
            9: "wetland",
        },
        "esa": {
            10: "forest",
            20: "shrub",
            30: "grass",
            40: "cropland",
            50: "urban",
            60: "bare",
            70: "snow_ice",
            80: "water",
            90: "wetland",
            95: "forest",
            100: "moss",
        },
        "copernicus": {
            20: "shrub",
            30: "grass",
            40: "cropland",
            50: "urban",
            60: "bare",
            70: "snow_ice",
            80: "water",
            90: "wetland",
            100: "moss",
            200: "ocean",
            **dict.fromkeys([111, 112, 113, 114, 115, 116, 121, 122, 123, 124, 125, 126], "forest"),
        },
    }
    for product, mapping in classes.items():
        path = ROOT / cfg["products"][product]["classification"]
        if product == "clcd":
            labels = read_clcd(path).set_index("code").class_name.to_dict()
        else:
            table = pd.read_csv(path)
            labels = dict(zip(table.iloc[:, 0], table.iloc[:, 1], strict=True))
        for code, group in mapping.items():
            row = generic_spec(group)
            if product == "copernicus" and group == "forest":
                row["plant_sequence"] = (
                    "frse" if code % 10 in {1, 2} else "frsd" if code % 10 in {3, 4} else "frst"
                )
                row["parameter_note"] = "open_closed_identity_retained_no_unmeasured_density_change"
            if product == "esa" and code == 95:
                row = spec(
                    "forest",
                    "wetf",
                    model_role="tidal_wetland_special",
                    management="tidal_wetland_configuration",
                    note="mangrove_proxy",
                )
            records.append(
                {
                    "product": product,
                    "source_code": code,
                    "source_label": labels[code],
                    "level1": "",
                    "coarse_code": 0,
                    "landuse_name": f"{product}_{code:03d}",
                    **row,
                }
            )
    result = pd.DataFrame(records)
    if result.duplicated(["product", "source_code"]).any():
        raise ValueError("Duplicate land-cover mapping keys")
    return result


def write_raster(path, values, template):
    ds = gdal.GetDriverByName("GTiff").Create(
        str(path), template.RasterXSize, template.RasterYSize, 1, gdal.GDT_Byte, OPTIONS
    )
    ds.SetGeoTransform(template.GetGeoTransform())
    ds.SetProjection(template.GetProjection())
    ds.GetRasterBand(1).SetNoDataValue(0)
    ds.GetRasterBand(1).WriteArray(values)
    ds.FlushCache()


def warp_product(product, cfg, grid, out, review):
    start = time.monotonic()
    source = ROOT / cfg["products"][product]["raster"]
    template = gdal.Open(str(grid))
    gt = template.GetGeoTransform()
    width, height = template.RasterXSize, template.RasterYSize
    valid = template.ReadAsArray() != template.GetRasterBand(1).GetNoDataValue()
    ds = gdal.Open(str(source))
    metadata = {
        "width": ds.RasterXSize,
        "height": ds.RasterYSize,
        "transform": ds.GetGeoTransform(),
        "crs_wkt": ds.GetProjection(),
        "nodata": ds.GetRasterBand(1).GetNoDataValue(),
        "metadata": ds.GetMetadata(),
    }
    for method in ["mode", "near"]:
        path = (
            out / f"{product}_300m.tif" if method == "mode" else review / f"_{product}_nearest.tif"
        )
        target = gdal.Warp(
            str(path),
            ds,
            outputBounds=[gt[0], gt[3] + height * gt[5], gt[0] + width * gt[1], gt[3]],
            width=width,
            height=height,
            dstSRS=template.GetProjection(),
            srcNodata=-9999 if product == "fine" else 0,
            dstNodata=0,
            outputType=gdal.GDT_Byte,
            resampleAlg=method,
            overviewLevel="NONE",
            multithread=True,
            warpMemoryLimit=256,
            warpOptions=["NUM_THREADS=2"],
            creationOptions=OPTIONS,
        )
        values = target.ReadAsArray()
        if product == "copernicus":
            values[values == 255] = 0
        values[~valid] = 0
        target.GetRasterBand(1).WriteArray(values)
        target.FlushCache()
        target = None
    metadata["seconds"] = time.monotonic() - start
    write_json(review / f"{product}_source.json", metadata)
    print(f"{product}: mode + nearest comparison complete ({metadata['seconds']:.1f}s)", flush=True)


def fine_fractions(cfg, template, basin, out, review):
    """Retain minority classes using one-hot average warps, independent of mode."""
    source = gdal.Open(str(ROOT / cfg["products"]["fine"]["raster"]))
    native = source.ReadAsArray()
    binary = gdal.GetDriverByName("MEM").Create(
        "", source.RasterXSize, source.RasterYSize, 1, gdal.GDT_Byte
    )
    binary.SetGeoTransform(source.GetGeoTransform())
    binary.SetProjection(source.GetProjection())
    binary.GetRasterBand(1).SetNoDataValue(255)
    gt = template.GetGeoTransform()
    width, height = template.RasterXSize, template.RasterYSize
    result = gdal.GetDriverByName("GTiff").Create(
        str(out / "fine_fractions_300m.tif"),
        width,
        height,
        48,
        gdal.GDT_Float32,
        options=[*OPTIONS, "INTERLEAVE=BAND", "PREDICTOR=3", "BIGTIFF=YES"],
    )
    result.SetGeoTransform(gt)
    result.SetProjection(template.GetProjection())
    valid = template.ReadAsArray() != template.GetRasterBand(1).GetNoDataValue()
    total = np.zeros((height, width), np.float32)
    records = []
    for code in range(1, 49):
        indicator = (native == code).astype(np.uint8)
        indicator[native == source.GetRasterBand(1).GetNoDataValue()] = 255
        binary.GetRasterBand(1).WriteArray(indicator)
        warped = gdal.Warp(
            "",
            binary,
            format="MEM",
            outputType=gdal.GDT_Float32,
            outputBounds=[gt[0], gt[3] + height * gt[5], gt[0] + width * gt[1], gt[3]],
            width=width,
            height=height,
            dstSRS=template.GetProjection(),
            resampleAlg="average",
            srcNodata=255,
            dstNodata=0,
            warpMemoryLimit=256,
            multithread=True,
            warpOptions=["NUM_THREADS=4"],
        )
        values = warped.ReadAsArray()
        values[~valid] = 0
        if np.any((values < 0) | (values > 1)):
            raise ValueError("Invalid land-cover fraction")
        result.GetRasterBand(code).WriteArray(values)
        result.GetRasterBand(code).SetDescription(f"fine_class_{code:02d}")
        total += values
        records.append(
            {
                "code": code,
                "area_km2": float(values[basin].sum(dtype=np.float64) * 0.09),
                "positive_basin_cells": int(np.count_nonzero(values[basin])),
            }
        )
        warped = None
        if code % 8 == 0:
            print(f"Fine fractions: {code}/48", flush=True)
    result.FlushCache()
    result = None
    if not np.allclose(total[basin], 1, atol=2e-6):
        raise ValueError("Fine fractions do not sum to one in the reference basin")
    pd.DataFrame(records).to_csv(review / "fine_fractional_areas.csv", index=False)


def fill_basin_gaps(arrays, basin, template, out, review):
    """Fill small gaps from the nearest original same-product cell within 3 km."""
    records = []
    flags = np.zeros(basin.shape, np.uint8)
    for bit, (product, values) in enumerate(arrays.items()):
        edits = []
        for row, col in np.argwhere(basin & (values == 0)):
            r0, r1 = max(0, row - 10), min(values.shape[0], row + 11)
            c0, c1 = max(0, col - 10), min(values.shape[1], col + 11)
            rr, cc = np.nonzero(values[r0:r1, c0:c1])
            distances = (rr + r0 - row) ** 2 + (cc + c0 - col) ** 2
            if not len(distances) or distances.min() > 100:
                raise ValueError(f"Unfillable {product} gap at {row}, {col}")
            k = distances.argmin()
            sr, sc = int(rr[k] + r0), int(cc[k] + c0)
            code = int(values[sr, sc])
            edits.append((row, col, code))
            records.append(
                {
                    "product": product,
                    "row": int(row),
                    "column": int(col),
                    "source_row": sr,
                    "source_column": sc,
                    "original_code": 0,
                    "filled_code": code,
                    "distance_m": float(np.sqrt(distances[k]) * 300),
                }
            )
        for row, col, code in edits:
            values[row, col] = code
            flags[row, col] |= 1 << bit
        if edits:
            write_raster(out / f"{product}_300m.tif", values, template)
    write_raster(out / "gap_fill_mask.tif", flags, template)
    pd.DataFrame(
        records,
        columns=[
            "product",
            "row",
            "column",
            "source_row",
            "source_column",
            "original_code",
            "filled_code",
            "distance_m",
        ],
    ).to_csv(review / "gap_fills.csv", index=False)


def export_parameters(cfg, lookup, out):
    reference = ROOT / cfg["parameter_reference"]
    lines = (reference / "plants.plt").read_text().splitlines()
    header = lines[1].split()
    rows = {line.split()[0]: line for line in lines[2:] if line.strip()}
    needed = sorted(
        {plant for sequence in lookup.plant_sequence for plant in sequence.split(";") if plant}
    )
    if set(needed) - rows.keys():
        raise ValueError("Plant reference missing: " + str(set(needed) - rows.keys()))
    (out / "plants.plt").write_text(
        "\n".join(["Selected fixed SWAT+ reference plants", lines[1], *(rows[p] for p in needed)])
        + "\n",
        encoding="ascii",
    )
    parameter_rows = []
    for plant in needed:
        tokens = rows[plant].split()
        record = dict(zip(header[:-1], tokens[: len(header) - 1], strict=True))
        record["description"] = " ".join(tokens[len(header) - 1 :])
        record["source"] = str((reference / "plants.plt").relative_to(ROOT))
        parameter_rows.append(record)
    pd.DataFrame(parameter_rows).to_csv(
        out / "plant_parameters.csv", index=False, encoding="utf-8-sig"
    )
    for filename, column in [("cntable.lum", "cn2_template"), ("ovn_table.lum", "ovn_template")]:
        lines = (reference / filename).read_text().splitlines()
        rows = {line.split()[0]: line for line in lines[2:] if line.strip()}
        needed = sorted(set(lookup[column]) - {""})
        if set(needed) - rows.keys():
            raise ValueError(f"Unknown {filename} lookup")
        (out / filename).write_text(
            "\n".join([lines[0], lines[1], *(rows[n] for n in needed)]) + "\n"
        )
    # Management requirements are machine-readable; they are NOT a runnable schedule.
    policies = lookup[["management_policy", "water_regime", "model_role"]].drop_duplicates()
    policies["implementation_stage"] = "stage3_HRU_management_and_water_allocation"
    policies["calendar_source"] = "not_in_landcover_data"
    policies["irrigation_amount_source"] = "not_in_landcover_data"
    policies.to_csv(out / "management_requirements.csv", index=False, encoding="utf-8-sig")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))["landcover"]
    out, review = ROOT / cfg["outputs"], ROOT / "project/data_review/landcover"
    out.mkdir(parents=True, exist_ok=True)
    review.mkdir(parents=True, exist_ok=True)
    gdal.SetCacheMax(512 * 1024**2)
    gdal.SetConfigOption("GDAL_DATA", str(ROOT / ".venv/Library/share/gdal"))
    lookup = make_lookup(cfg)
    lookup.to_csv(out / "landcover_lookup.csv", index=False, encoding="utf-8-sig")
    export_parameters(cfg, lookup, out)
    grid = ROOT / cfg["grid"]
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(warp_product, p, cfg, grid, out, review) for p in cfg["products"]]
        for job in as_completed(jobs):
            job.result()
    template = gdal.Open(str(grid))
    arrays = {p: gdal.Open(str(out / f"{p}_300m.tif")).ReadAsArray() for p in cfg["products"]}
    coarse_lut = np.zeros(256, np.uint8)
    fine_lookup = lookup[lookup["product"] == "fine"]
    coarse_lut[fine_lookup.source_code] = fine_lookup.coarse_code
    arrays["coarse"] = coarse_lut[arrays["fine"]]
    write_raster(out / "coarse_300m.tif", arrays["coarse"], template)
    basin_ds = gdal.GetDriverByName("MEM").Create(
        "", template.RasterXSize, template.RasterYSize, 1, gdal.GDT_Byte
    )
    basin_ds.SetGeoTransform(template.GetGeoTransform())
    basin_ds.SetProjection(template.GetProjection())
    vectors = ogr.Open(str(ROOT / "data/Preprocessed/terrain/hydrography.gpkg"))
    gdal.RasterizeLayer(
        basin_ds, [1], vectors.GetLayerByName("reference_boundary"), burn_values=[1]
    )
    basin = basin_ds.ReadAsArray() == 1
    fill_basin_gaps(arrays, basin, template, out, review)
    arrays["coarse"] = coarse_lut[arrays["fine"]]
    write_raster(out / "coarse_300m.tif", arrays["coarse"], template)
    fine_fractions(cfg, template, basin, out, review)
    valid = template.ReadAsArray() != template.GetRasterBand(1).GetNoDataValue()
    common = valid.copy()
    for p, values in arrays.items():
        expected = set(lookup.loc[lookup["product"] == p, "source_code"])
        unknown = set(np.unique(values)) - expected - {0}
        if unknown:
            raise ValueError(f"Unmapped {p} categories: {unknown}")
        common &= values > 0
    write_raster(out / "comparison_valid_mask.tif", common.astype(np.uint8), template)
    areas, resampling, stats, harmonized = [], [], {}, {}
    pixel_area = abs(template.GetGeoTransform()[1] * template.GetGeoTransform()[5]) / 1e6
    for p, values in arrays.items():
        mapping = lookup[lookup["product"] == p]
        lut = np.zeros(256, np.uint8)
        lut[mapping.source_code] = mapping.common_code
        harmonized[p] = lut[values]
        for domain, mask in [("reference_basin", basin), ("common_basin", basin & common)]:
            codes, counts = np.unique(values[mask], return_counts=True)
            areas.extend(
                {
                    "product": p,
                    "domain": domain,
                    "code": int(c),
                    "pixels": int(n),
                    "area_km2": n * pixel_area,
                }
                for c, n in zip(codes, counts, strict=True)
            )
        near_path = review / f"_{p}_nearest.tif"
        if near_path.exists():
            near = gdal.Open(str(near_path)).ReadAsArray()
            for code in sorted(set(mapping.source_code)):
                n = int(((near == code) & basin).sum())
                m = int(((values == code) & basin).sum())
                resampling.append(
                    {
                        "product": p,
                        "code": int(code),
                        "nearest_area_km2": n * pixel_area,
                        "mode_area_km2": m * pixel_area,
                        "delta_km2": (m - n) * pixel_area,
                    }
                )
            del near
            near_path.unlink()
        stats[p] = {
            "classes_on_grid": sorted(int(c) for c in np.unique(values) if c),
            "missing_basin_pixels": int(((values == 0) & basin).sum()),
            "missing_basin_km2": float(((values == 0) & basin).sum() * pixel_area),
        }
    pd.DataFrame(areas).to_csv(review / "class_areas.csv", index=False)
    if resampling:
        pd.DataFrame(resampling).to_csv(review / "resampling_sensitivity.csv", index=False)
    cross = []
    for p in cfg["products"]:
        if p == "fine":
            continue
        pairs = (
            harmonized["fine"][basin & common].astype(np.int32) * 100
            + harmonized[p][basin & common]
        )
        codes, counts = np.unique(pairs, return_counts=True)
        cross.extend(
            {
                "comparison": p,
                "fine_group": int(c // 100),
                "other_group": int(c % 100),
                "pixels": int(n),
                "area_km2": n * pixel_area,
            }
            for c, n in zip(codes, counts, strict=True)
        )
    pd.DataFrame(cross).to_csv(review / "cross_product_groups.csv", index=False)
    write_json(
        review / "summary.json",
        {
            "products": stats,
            "reference_basin_km2": float(basin.sum() * pixel_area),
            "common_basin_km2": float((basin & common).sum() * pixel_area),
            "lookup_rows": len(lookup),
            "common_codes": COMMON,
        },
    )
    write_json(review / "configuration.json", cfg)
    paths = [ROOT / cfg["grid"], ROOT / "config.yaml", Path(__file__)]
    for product in cfg["products"].values():
        paths += [ROOT / product["raster"], ROOT / product["classification"]]
    paths += [
        ROOT / cfg["parameter_reference"] / f
        for f in ["plants.plt", "cntable.lum", "ovn_table.lum"]
    ]
    write_json(
        review / "source_files.json",
        [{"path": str(p.relative_to(ROOT)), "sha256": checksum(p)} for p in paths],
    )
    print(json.dumps(stats, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
