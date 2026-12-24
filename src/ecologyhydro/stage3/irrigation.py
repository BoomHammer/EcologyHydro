"""Attach supply-limited agricultural irrigation to the compact SWAT+ routing network."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
ANCHORS = dict(
    zip(
        ["龙羊峡入库", "兰州", "头道拐", "龙门", "三门峡", "花园口", "利津"],
        [
            "龙羊峡以上",
            "龙羊峡至兰州",
            "兰州至头道拐",
            "头道拐至龙门",
            "龙门至三门峡",
            "三门峡至花园口",
            "花园口以下",
        ],
        strict=True,
    )
)


def drainage_regions(sites, reaches):
    """First downstream accounting boundary, excluding internal sinks."""
    regions = {int(sites.at[s, "candidate_taudem_link"]): region for s, region in ANCHORS.items()}
    for link in reaches.index:
        k = link
        seen = set()
        while k >= 0 and k not in regions:
            if k in seen:
                raise ValueError("Cycle in drainage regions")
            seen.add(k)
            k = reaches.at[k, "downstream"]
        regions[link] = regions.get(k)
    return regions


def configure(project):
    folder = project / "TxtInOut"
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    reaches = pd.read_csv(project / "channels.csv").set_index("link")
    regions = drainage_regions(sites, reaches)
    units = pd.read_csv(project / "units.csv")
    units = units[units.fine_class.between(1, 17)].copy()
    units["region"] = units.link.map(regions)
    hectares = units.groupby("region").area_ha.sum()
    source = ROOT / "data/Hydrology/黄河水文年报"
    depths = {}
    for kind, label in [("aqu", "地下水"), ("sdc", "地表水")]:
        table = pd.read_csv(source / f"{label}取用水量分行业2011-2024.csv")
        agriculture = table[table["行业"] == "农业"].set_index("水资源二级区")
        volumes = agriculture[[str(y) for y in range(2011, 2020)]].median(axis=1)
        depths[kind] = volumes * 1e8 / (hectares * 10)
    shallow = {}
    for row in (folder / "aquifer.con").read_text().splitlines()[2:]:
        fields = row.split()
        shallow.setdefault(int(fields[2]), int(fields[0]))
    path = folder / "management.sch"
    manual = {}
    rows = path.read_text().splitlines()
    i = 2
    while i < len(rows):
        name, count, auto = rows[i].split()
        if auto != "0":
            raise ValueError("Expected an unmodified manual crop calendar")
        manual[name] = rows[i + 1 : i + 1 + int(count)]
        i += 1 + int(count)
    land = (folder / "landuse.lum").read_text().splitlines()
    landuses = {row.split()[0]: row.split() for row in land[2:]}
    hrus = (folder / "hru-data.hru").read_text().splitlines()
    dtl = (folder / "lum.dtl").read_text().splitlines()
    table_count = int(dtl[1])
    records = []
    days = range(130, 241, 10)
    for link, group in units.groupby("link"):
        region = regions[link]
        if not region:
            continue
        table = f"ir{link}"
        active = [
            (kind, depths[kind].get(region, 0))
            for kind in depths
            if depths[kind].get(region, 0) > 0
        ]
        if not active:
            continue
        schedule = [
            (kind, day + offset, min(depth / len(days), 25))
            for offset, (kind, depth) in enumerate(active)
            for day in days
        ]
        n = len(schedule)
        dtl.extend(
            [
                "",
                "name conds alts acts",
                f"{table} {n} {n} {len(active)}",
                "var obj obj_num lim_var lim_op lim_const " + " ".join(f"a{i}" for i in range(n)),
            ]
        )
        for j, (_, day, _) in enumerate(schedule):
            flags = ["-"] * n
            flags[j] = "="
            dtl.append(f"jday hru 0 null - {day} " + " ".join(flags))
        dtl.append("act_typ obj obj_num name option const const2 fp outcome")
        for kind, depth in active:
            obj = shallow[link] if kind == "aqu" else reaches.at[link, "swat_channel_id"]
            mm = min(depth / len(days), 25)
            flags = ["y" if source_kind == kind else "n" for source_kind, _, _ in schedule]
            dtl.append(
                f"irrigate {kind} {obj} sprinkler sprinkler_med {mm:.6f} 12 null " + " ".join(flags)
            )
            records.append((link, region, kind, obj, group.area_ha.sum(), depth, mm * len(days)))
        table_count += 1
        for unit in group.itertuples():
            fields = hrus[unit.hru_id + 1].split()
            lu = landuses[fields[5]].copy()
            ops = manual[lu[3]]
            lu[0], lu[3] = f"il{unit.hru_id}", f"im{unit.hru_id}"
            rows.extend([f"{lu[3]} {len(ops)} 1", table, *ops])
            land.append(" ".join(lu))
            fields[5] = lu[0]
            hrus[unit.hru_id + 1] = " ".join(fields)
    dtl[1] = str(table_count)
    for name, lines in [
        ("lum.dtl", dtl),
        ("management.sch", rows),
        ("landuse.lum", land),
        ("hru-data.hru", hrus),
    ]:
        (folder / name).write_text("\n".join(lines) + "\n")
    pd.DataFrame(
        records,
        columns=[
            "link",
            "region",
            "source",
            "object_id",
            "irrigated_ha",
            "regional_demand_mm",
            "annual_requested_mm",
        ],
    ).to_csv(project / "irrigation_assumptions.csv", index=False)
