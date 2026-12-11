"""Cache area-weighted crop locations on the common 300 m basin grid."""

from pathlib import Path

import numpy as np
import pandas as pd
from osgeo import gdal

DATA = Path(__file__).resolve().parents[3] / "data/Preprocessed"


def prepare():
    gdal.UseExceptions()
    links = gdal.Open(str(DATA / "terrain/subcatchments.tif"))
    weather = gdal.Open(str(DATA / "climate/climate_cells_300m.tif"))
    cover = gdal.Open(str(DATA / "landcover/fine_fractions_300m.tif"))
    transform = links.GetGeoTransform()
    for grid in (weather, cover):
        if (
            grid.GetGeoTransform() != transform
            or (grid.RasterXSize, grid.RasterYSize) != (links.RasterXSize, links.RasterYSize)
            or not grid.GetSpatialRef().IsSame(links.GetSpatialRef())
        ):
            raise ValueError("Crop location grids differ")
    records = []
    for row in range(0, links.RasterYSize, 128):
        window = (0, row, links.RasterXSize, min(128, links.RasterYSize - row))
        values = links.ReadAsArray(*window)
        mask = (values > 0) & (weather.ReadAsArray(*window) > 0)
        rr, cc = np.nonzero(mask)
        ids, groups = np.unique(values[mask], return_inverse=True)
        x = transform[0] + (cc + 0.5) * transform[1] + (rr + row + 0.5) * transform[2]
        y = transform[3] + (cc + 0.5) * transform[4] + (rr + row + 0.5) * transform[5]
        for code in range(1, 20):
            weights = cover.GetRasterBand(code).ReadAsArray(*window)[mask]
            total = np.bincount(groups, weights, minlength=len(ids))
            keep = total > 0
            records.append(
                pd.DataFrame(
                    dict(
                        link=ids[keep],
                        fine_class=code,
                        weight=total[keep],
                        weighted_x=np.bincount(groups, weights * x, minlength=len(ids))[keep],
                        weighted_y=np.bincount(groups, weights * y, minlength=len(ids))[keep],
                    )
                )
            )
    result = pd.concat(records).groupby(["link", "fine_class"], as_index=False).sum()
    result.to_csv(DATA / "stage3/basin/crop_locations.csv", index=False)


if __name__ == "__main__":
    prepare()
