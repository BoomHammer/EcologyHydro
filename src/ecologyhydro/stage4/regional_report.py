"""Spatial transfer diagnostics of the frozen exploratory profiles."""

from html import escape

import pandas as pd

from ecologyhydro.swat.runner import sha256, write_json

from .charts import LABELS, chart, display
from .evaluation import observations, scores
from .regional import DEST, GAUGES, OPTIONS, location, lock, mapping, reservoir_table, save, series
from .simulation import CFG, ROOT, check_run, read_json


def backtest(water, sediment):
    """The retrospective years never enter the two model searches."""
    obs = observations("backtest")
    frames = []
    records = []
    for metric, selected in [("runoff", water), ("sediment", sediment)]:
        part = obs.loc[obs.metric.eq(metric)].copy()
        part["selected"] = selected
        for label, name in [
            ("pilot", "pilot"),
            ("reference", "reference"),
            ("regional_water", water),
            ("regional", selected),
        ]:
            part[label] = series(part, name, metric)
        part["error"] = part.regional - part.observed
        part["error_pct"] = 100 * part.error / part.observed.replace(0, float("nan"))
        frames.append(part)
        for station, group in part.groupby("station"):
            result = dict(
                station=station, metric=metric, unit=group.unit.iloc[0], selected=selected
            )
            for label in ["pilot", "reference", "regional_water", "regional"]:
                result.update(
                    {f"{label}_{k}": v for k, v in scores(group.observed, group[label]).items()}
                )
            result["rmse_change"] = result["regional_rmse"] - result["pilot_rmse"]
            result["vs_pilot"] = (
                "unchanged"
                if result["rmse_change"] == 0
                else "better"
                if result["rmse_change"] < 0
                else "worse"
            )
            records.append(result)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(records)


def routing_table(water):
    network = mapping()
    tables = []
    rows = observations("backtest")
    observed = rows[rows.metric.eq("runoff")].pivot(
        index="year", columns="station", values="observed"
    )
    for name in ["pilot", water]:
        channels = pd.read_csv(location(name) / "channel_water_audit.csv")
        stations = check_run(location(name)).pivot(
            index="yr", columns="station", values="volume_m3"
        )
        for group in range(3):
            part = channels[channels.unit.map(network).eq(group)]
            terms = part.groupby("yr")[
                ["precip", "evap", "seep", "storage_change_m3", "unaccounted_m3"]
            ]
            annual = terms.sum(min_count=1)
            annual["run"] = name
            upper, lower = GAUGES[group : group + 2]
            annual["from_station"] = upper
            annual["to_station"] = lower
            annual["upstream_m3"] = stations[upper]
            annual["downstream_m3"] = stations[lower]
            annual["increment_m3"] = annual.downstream_m3 - annual.upstream_m3
            if upper in observed and lower in observed:
                annual["observed_increment_m3"] = observed[lower] - observed[upper]
                annual["increment_error_m3"] = annual.increment_m3 - annual.observed_increment_m3
            tables.append(annual.reset_index())
    return pd.concat(tables, ignore_index=True)


def sediment_budget(water, sediment):
    """Account for the gauge deficit with a fixed downstream net contribution.

    The pass-through calculation is an arithmetic diagnostic only. No remobilization
    of old deposits or downstream channel adjustment is assumed.
    """
    obs = pd.concat([observations("calibration"), observations("backtest")], ignore_index=True)
    rows = obs[obs.station.eq(GAUGES[0]) & obs.metric.eq("sediment")].copy()
    rows["control_t"] = series(rows, water, "sediment")
    rows["selected_t"] = series(rows, sediment, "sediment")
    for label, name in [("control", water), ("selected", sediment)]:
        res = reservoir_table(name)
        lake = res[res.gis_id.eq(116)].set_index("yr")
        for key in ["sed_in", "sed_out", "apparent_retention_t", "out_in_pct"]:
            rows[f"{label}_{key}"] = rows.year.map(lake[key])
    rows["control_downstream_net_t"] = rows.control_t - rows.control_sed_out
    rows["pass_through_scenario_t"] = rows.control_downstream_net_t + rows.control_sed_in
    rows["remaining_gap_t"] = rows.observed - rows.pass_through_scenario_t
    return rows


def audit_runs():
    records = []
    for name in [*OPTIONS["profiles"], *OPTIONS["liujiaxia"]]:
        folder = location(name)
        report = read_json(folder / "run.json")
        water = pd.read_csv(folder / "annual_audit.csv")
        records.append(
            dict(
                run=name,
                elapsed_seconds=report["elapsed_seconds"],
                peak_rss_bytes=report["peak_rss_bytes"],
                max_abs_land_residual_mm=water.land_residual_mm.abs().max(),
                lake_years=len(pd.read_csv(folder / "lake_audit.csv")),
                station_years=len(check_run(folder)),
                manifest_sha256=sha256(folder / "inputs.json"),
                station_sha256=sha256(folder / "station_annual.csv"),
            )
        )
    return pd.DataFrame(records)


def write_report(winner, sediment):
    lock(
        "evaluation.json",
        dict(
            water=sha256(DEST / "regional_fit.json"),
            sediment=sha256(DEST / "reservoir_fit.json"),
            periods=CFG["backtest"],
            independent=False,
        ),
    )
    annual, results = backtest(winner, sediment)
    save(annual, "annual_errors.csv")
    save(results, "station_scores.csv")
    save(routing_table(winner), "reach_water.csv")
    budget = sediment_budget(winner, sediment)
    save(budget, "liujiaxia_budget.csv")
    save(audit_runs(), "run_log.csv")
    findings = {}
    for metric, group in results.groupby("metric"):
        findings[metric] = {
            k: group[group.vs_pilot.eq(k)].station.tolist()
            for k in ["better", "worse", "unchanged"]
        }
    files = [
        *sorted((ROOT / "src/ecologyhydro/stage4").glob("*.py")),
        ROOT / "scripts/run_stage4_regional.py",
        ROOT / "scripts/run_stage3_tangnaihai.py",
        ROOT / "scripts/audit_stage3_basin.py",
        ROOT / "scripts/run_stage4.py",
        ROOT / "src/ecologyhydro/swat/runner.py",
    ]
    write_json(
        DEST / "assessment.json",
        dict(
            scope="exploratory_only",
            basin_accepted=False,
            independent=False,
            results=findings,
            source_sha256={p.relative_to(ROOT).as_posix(): sha256(p) for p in files},
        ),
    )
    render(annual, results, winner, sediment, budget)
    print(
        results[
            [
                "station",
                "metric",
                "regional_nse",
                "regional_pbias_pct",
                "regional_rmse",
                "pilot_rmse",
                "vs_pilot",
            ]
        ].to_string(index=False)
    )


def render(annual, results, water, sediment, budget):
    content = []
    for metric, selected in [("runoff", water), ("sediment", sediment)]:
        label, unit, _, scale = LABELS[metric]
        table = results[results.metric.eq(metric)].sort_values("rmse_change")
        content.append(
            f"<h2>{label} · {unit}</h2><div><table><tr><th>测站</th><th>年数</th>"
            "<th>原试点 RMSE</th><th>分区后 RMSE</th><th>变化</th><th>NSE</th>"
            "<th>KGE</th><th>偏差 %</th></tr>"
        )
        for row in table.itertuples():
            cells = [
                row.pilot_rmse / scale,
                row.regional_rmse / scale,
                row.rmse_change / scale,
                row.regional_nse,
                row.regional_kge,
                row.regional_pbias_pct,
            ]
            values = "".join(f"<td>{display(v)}</td>" for v in cells)
            content.append(
                f'<tr class="{row.vs_pilot}"><td>{escape(row.station)}</td>'
                f"<td>{row.regional_n}</td>{values}</tr>"
            )
        content.append("</table></div>")
        profiles = (
            list(OPTIONS["profiles"]) if metric == "runoff" else [water, *OPTIONS["liujiaxia"]]
        )
        names = ["pilot", selected, *[s for s in profiles if s != selected]]
        members = [check_run(location(n)) for n in names]
        for gauge in [*GAUGES[1:]] if metric == "runoff" else [GAUGES[0]]:
            points = annual[annual.station.eq(gauge) & annual.metric.eq(metric)]
            if not points.empty:
                content.append(f"<h3>{escape(gauge)}</h3>" + chart(points, metric, members))
    peak = budget[budget.period.eq("calibration")].sort_values("observed").iloc[-1]
    content.append(
        f"<h2>刘家峡至兰州 · {int(peak.year)} 年泥沙收支</h2>"
        f"<p>兰州公报为 {peak.observed / 1e4:,.1f} 万吨，"
        f"原方案模拟 {peak.control_t / 1e4:,.1f} 万吨，"
        f"本轮模拟 {peak.selected_t / 1e4:,.1f} 万吨。</p>"
        f"<p>原方案中，刘家峡入沙 {peak.control_sed_in / 1e4:,.1f} 万吨，"
        f"出沙 {peak.control_sed_out / 1e4:,.1f} 万吨。"
        f"若当年来沙全部下泄，保持刘家峡到兰州的区间净输沙不变，"
        f"兰州年输沙约为 {peak.pass_through_scenario_t / 1e4:,.1f} 万吨。"
        "这一估算不含旧淤积物冲刷和下游河道响应，只用于判断缺口量级。</p>"
    )
    body = "".join(content)
    html = """<!doctype html><html lang="zh-CN"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>黄河流域 · 分区与水库试验</title>
    <style>
    body{background:#f1f5f6;color:#163342;font:15px/1.65 "Microsoft YaHei",sans-serif;
    max-width:980px;margin:auto;padding:24px}h1{font-size:26px}h2{margin-top:36px}
    svg{width:100%;background:white;font-size:14px;fill:#435f6e;border-radius:8px}
    div{overflow:auto}table{width:100%;white-space:nowrap;border-collapse:collapse;background:white;
    font-variant-numeric:tabular-nums}td,th{text-align:right;padding:8px 12px;
    border-bottom:1px solid #dce6e8}th{background:#204653;color:white}
    td:first-child,th:first-child{text-align:left}td:nth-child(5){font-weight:bold}
    .better td:nth-child(5){color:#006e67}.worse td:nth-child(5){color:#b0400f}
    h3{display:inline-block;margin-right:1em}aside{background:#fff8e7;padding:12px 16px}
    @media print{svg,table{break-inside:avoid}}
    </style><body><h1>黄河流域 · 分区与水库试验</h1>
    <aside>探索性回测。下游筛选使用待原公报核实的年表。回测年份已参与模型开发，不能视为独立验证。</aside>
    <p>表中误差变化为新方案减原试点，负值表示改善。模拟偏高时偏差为正。每站只使用有来源依据的回测年份。</p>
    <p><b style="color:#cf531a">● 回测观测</b>　<b style="color:#006e67">━ 分区方案</b>　
    ┄ 兰州原试点　浅绿色表示本轮试验范围。图中率定期只展示模拟过程。</p>"""
    (DEST / "index.html").write_text(html + body + "</body></html>", encoding="utf-8")
