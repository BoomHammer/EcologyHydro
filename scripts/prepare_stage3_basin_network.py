"""Prepare the common TauDEM network for basin experiments and retain station review flags."""

from collections import deque
from pathlib import Path

import numpy as np
import pandas as pd
from osgeo import ogr

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"


def prepare():
    ogr.UseExceptions()
    weather = pd.read_csv(DATA / "climate/subcatchment_climate_weights.csv")
    area = weather.groupby("subcatchment_id").area_km2.sum()
    network = ogr.Open(str(DATA / "terrain/channels.gpkg"))
    downstream = {}
    length = {}
    for feature in network.GetLayer():
        link = feature["LINKNO"]
        downstream[link] = feature["DSLINKNO"]
        length[link] = feature["Length"]

    # Include connector reaches even where the reference boundary supplies no lateral area.
    stations = pd.read_csv(ROOT / "data/Preprocessed/stage3/station_locations.csv")
    gauges = stations.candidate_taudem_link.dropna().astype(int)
    selected = set()
    for start in set(area.index) | set(gauges):
        link = start
        while link >= 0 and link not in selected:
            selected.add(link)
            link = downstream[link]

    ordered = sorted(selected)
    incoming = dict.fromkeys(ordered, 0)
    accumulated = area.reindex(ordered, fill_value=0).to_dict()
    for link in ordered:
        target = downstream[link]
        if target >= 0:
            incoming[target] += 1
    queue = deque(link for link in ordered if incoming[link] == 0)
    processed = 0
    while queue:
        link = queue.popleft()
        processed += 1
        target = downstream[link]
        if target >= 0:
            accumulated[target] += accumulated[link]
            incoming[target] -= 1
            if incoming[target] == 0:
                queue.append(target)
    sinks = [link for link in ordered if downstream[link] < 0]
    if processed != len(ordered) or not np.isclose(sum(accumulated[s] for s in sinks), area.sum()):
        raise ValueError("Basin routing cycle or contributing area mismatch")

    domain = pd.DataFrame(index=pd.Index(ordered, name="taudem_link"))
    domain["downstream_link"] = pd.Series(downstream)
    domain["length_m"] = pd.Series(length)
    domain["local_mapped_km2"] = area.reindex(ordered, fill_value=0)
    domain["upstream_mapped_km2"] = pd.Series(accumulated)
    dominant = (
        weather.sort_values(
            ["subcatchment_id", "area_km2", "cell_id"], ascending=[True, False, True]
        )
        .drop_duplicates("subcatchment_id")
        .set_index("subcatchment_id")
    )
    domain["local_weather_station"] = dominant.station
    stations["reach_end_mapped_km2"] = stations.candidate_taudem_link.map(accumulated)
    stations["shared_candidate"] = stations.candidate_taudem_link.notna() & (
        stations.candidate_taudem_link.duplicated(keep=False)
    )
    output = DATA / "stage3/basin"
    output.mkdir(parents=True, exist_ok=True)
    domain.to_csv(output / "routing.csv")
    stations.to_csv(output / "station_routes.csv", index=False)


if __name__ == "__main__":
    prepare()
