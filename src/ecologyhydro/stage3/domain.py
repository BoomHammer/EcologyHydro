"""Group the mapped Yellow River drainage area at gauges, terminals and area thresholds."""

import sqlite3
from collections import deque
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[3] / "data/Preprocessed"
BASIN = DATA / "stage3/basin"


def aggregate_routes(net, breaks, target_km2):
    """Carry length and fall along the same largest-area path between retained outlets."""
    if not net.index.is_unique or not np.isfinite(net[["length_m", "drop_m"]]).all().all():
        raise ValueError("Missing geometry or duplicate link")
    if (net[["length_m", "drop_m"]] < 0).any().any():
        raise ValueError("Negative channel length or fall")
    breaks = set(breaks)
    links = net.downstream_link.to_dict()
    parents = dict.fromkeys(links, 0)
    for target in links.values():
        if target >= 0:
            parents[target] += 1
    queue = deque(k for k in links if parents[k] == 0)
    pending = net.local_mapped_km2.to_dict()
    order = []
    main_parent_area = dict.fromkeys(links, -1.0)
    for_length = net.length_m.to_dict()
    longest = dict.fromkeys(links, 0.0)
    fall = dict.fromkeys(links, 0.0)
    while queue:
        k = queue.popleft()
        order.append(k)
        target = links[k]
        longest[k] += for_length[k]
        fall[k] += net.at[k, "drop_m"]
        if target < 0 or pending[k] >= target_km2:
            breaks.add(k)
        if target >= 0:
            if k not in breaks:
                pending[target] += pending[k]
            if net.at[k, "upstream_mapped_km2"] > main_parent_area[target]:
                main_parent_area[target] = net.at[k, "upstream_mapped_km2"]
                longest[target] = 0.0 if k in breaks else longest[k]
                fall[target] = 0.0 if k in breaks else fall[k]
            parents[target] -= 1
            if parents[target] == 0:
                queue.append(target)
    if len(order) != len(net):
        raise ValueError("Cycle in basin network")
    owner = {}
    for k in reversed(order):
        owner[k] = k if k in breaks else owner[links[k]]
    routes = net.loc[sorted(breaks)].copy()
    routes["downstream_link"] = [owner.get(links[k], -1) for k in routes.index]
    routes["length_m"] = [max(300, longest[k]) for k in routes.index]
    routes["drop_m"] = pd.Series(fall)
    routes["path_slope"] = routes.drop_m / routes.length_m
    return routes, owner, order


def basin_inputs(project, target_km2=3000, source_lakes=False):
    net = pd.read_csv(BASIN / "routing.csv").set_index("taudem_link")
    uri = (DATA / "terrain/channels.gpkg").as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        terrain = pd.read_sql_query(
            "SELECT LINKNO, Length, strmDrop FROM channels", db, index_col="LINKNO"
        ).loc[net.index]
    if not np.allclose(net.length_m, terrain.Length, rtol=0, atol=1e-6):
        raise ValueError("Terrain changed. Rebuild basin routing before aggregation.")
    net["drop_m"] = terrain.strmDrop
    gauges = pd.read_csv(BASIN / "station_routes.csv")
    breaks = set(gauges.candidate_taudem_link.dropna().astype(int))
    if source_lakes:
        lakes = pd.read_csv(DATA / "stage3/tangnaihai/lake_connections.csv")
        breaks.update(lakes.set_index("lake_id").loc[[152, 155], "largest_d8_exit_link"])
    routes, owner, order = aggregate_routes(net, breaks, target_km2)
    links = net.downstream_link.to_dict()
    net["group_link"] = pd.Series(owner)
    net.to_csv(project / "reach_groups.csv")
    channel_ids = dict(zip(routes.index, range(1, len(routes) + 1), strict=True))
    gauges["swat_channel_id"] = gauges.candidate_taudem_link.map(channel_ids).astype("Int64")
    if gauges.swat_channel_id.count() != gauges.candidate_taudem_link.count():
        raise ValueError("Station reach omitted by aggregation")
    gauges.to_csv(project / "station_outputs.csv", index=False)
    ledger = pd.read_csv(BASIN / "candidate_units_5pct.csv")
    ledger["link"] = ledger.link.map(owner)
    profiles = pd.read_csv(DATA / "soil/soil_profiles.csv").soil_id
    ledger["valid_soil"] = ledger.soil.isin(profiles)
    keys = ["link", "lake_id", "fine_class", "valid_soil"]
    groups = ledger.groupby(keys)
    dominant = groups.assigned_km2.idxmax()
    # Preserve class and lake area, using the largest candidate's soil and slope.
    reduced = ledger.loc[dominant].set_index(keys)
    reduced["assigned_km2"] = groups.assigned_km2.sum()
    if not np.isclose(reduced.assigned_km2.sum(), net.local_mapped_km2.sum()):
        raise ValueError("Aggregated basin area mismatch")
    stations = pd.read_csv(DATA / "climate/stations.csv").set_index("station")
    locations = net.join(stations[["latitude", "longitude"]], on="local_weather_station")
    cell = {}
    for link, sites in locations.dropna(subset=["latitude"]).groupby("group_link"):
        coords = sites[["latitude", "longitude"]].to_numpy()
        center = np.average(coords, axis=0, weights=sites.local_mapped_km2)
        distance = (coords - center) * [1, np.cos(np.radians(center[0]))]
        cell[link] = sites.local_weather_station.iloc[np.argmin((distance**2).sum(axis=1))]
    # Connector-only gauge/terminal groups inherit the nearest routed upstream weather.
    for k in order:
        group = owner[k]
        if group in cell and links[k] >= 0:
            cell.setdefault(owner[links[k]], cell[group])
    if set(cell) != set(routes.index):
        raise ValueError("Missing forcing for a basin group")
    cells = pd.Series(cell).map(stations.cell_id)
    return routes, reduced.reset_index(), cells
