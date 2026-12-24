"""Standalone offline annual hydrographs. Gaps have no inferred observations."""

from html import escape

import numpy as np
import pandas as pd

from .calibration import frozen
from .simulation import CFG, OUT, check_run, folder_for

LABELS = {
    "runoff": ("年径流量", "亿 m³", "volume_m3", 1e8),
    "sediment": ("年输沙量", "万吨", "sediment_t", 1e4),
}


def chart(frame, metric, members):
    title, unit, col, scale = LABELS[metric]
    station = frame.station.iloc[0]
    obs = frame.set_index("year").observed / scale
    start, stop = CFG["calibration"][0], CFG["backtest"][1]
    years = list(range(start, stop + 1))
    curves = np.array(
        [
            data.loc[data.station.eq(station)].set_index("yr").loc[years, col].to_numpy() / scale
            for data in members
        ]
    )
    ceiling = max(curves.max(), obs.max(), 1e-9) * 1.08

    def x(year):
        return 76 + (year - start) * 760 / (stop - start)

    def y(value):
        return 243 - value / ceiling * 204

    def points(values):
        return [f"{x(year):.1f},{y(value):.1f}" for year, value in zip(years, values, strict=True)]

    border = x(CFG["backtest"][0] - 0.5)
    svg = [
        f'<svg viewBox="0 0 880 288" aria-label="{escape(station)}{title}" role="img">',
        f'<rect x="{border}" y="30" width="{857 - border}" height="213" fill="#f3f6fa"/>',
        '<text x="76" y="20">率定期</text>',
        f'<text x="{border + 12}" y="20">开发期回测</text>',
    ]
    for tick in np.linspace(0, ceiling, 5):
        h = y(tick)
        svg.extend(
            [
                f'<path d="M70 {h}H857" stroke="#d9e4e6"/>',
                f'<text x="62" y="{h + 5}" text-anchor="end">{tick:,.1f}</text>',
            ]
        )
    band = points(curves[1:].min(axis=0)) + points(curves[1:].max(axis=0))[::-1]
    svg.append(f'<polygon points="{" ".join(band)}" fill="#a2d9cf" opacity=".65"/>')
    for values, color, dash in [(curves[0], "#758599", "6 5"), (curves[1], "#006e67", "none")]:
        line = " ".join(points(values))
        svg.append(
            f'<polyline points="{line}" fill="none" stroke="{color}" '
            f'stroke-width="2.6" stroke-dasharray="{dash}"/>'
        )
    for i, year in enumerate(years):
        t = x(year)
        svg.append(f'<text x="{t}" y="267" text-anchor="middle">{year}</text>')
        if year in obs:
            svg.append(f'<circle cx="{t}" cy="{y(obs[year])}" r="5" fill="#cf531a"/>')
        value = f"{obs[year]:,.2f}" if year in obs else "无可用观测"
        svg.append(
            f'<rect x="{t - 24}" width="48" height="250" fill="transparent">'
            f"<title>{year} 年　观测 {value}　模拟 {curves[1, i]:,.2f} {unit}</title></rect>"
        )
    svg.append("</svg>")
    return f"<h3>{title}　<span>{unit}</span></h3>" + "".join(svg)


def display(number):
    return "—" if pd.isna(number) else f"{number:,.2f}"


def render(annual, results):
    curves = {}
    summary = []
    for metric in LABELS:
        decision = frozen(metric)
        stations = results[results.metric.eq(metric) & results.period.eq("backtest")]
        improved = int(stations.better_than_reference.sum())
        summary.append(f"{LABELS[metric][0]}有 {improved}/{len(stations)} 站回测 RMSE 低于原方案")
        names = [
            decision["selected"],
            *[k for k in decision["members"] if k != decision["selected"]],
        ]
        curves[metric] = [check_run(folder_for(n)) for n in ["reference", *names]]
    pages = []
    buttons = []
    stations = sorted(annual.station.unique(), key=lambda s: (s != CFG["station"], s))
    for i, station in enumerate(stations):
        title = escape(station)
        buttons.append(f'<button data-id="{i}">{title}</button>')
        scope = "率定试点" if station == CFG["station"] else "空间迁移诊断"
        section = [f'<section id="s{i}"><h2>{title} · {scope}</h2>']
        for metric, (_, unit, _, scale) in LABELS.items():
            rows = annual[annual.station.eq(station) & annual.metric.eq(metric)]
            if rows.empty:
                continue
            section.append(chart(rows, metric, curves[metric]))
            section.append(
                '<div class="scroll"><table><tr><th>时段</th><th>年数</th><th>NSE</th>'
                "<th>KGE</th><th>偏差 %</th><th>RMSE</th><th>原方案 RMSE</th>"
                "<th>均值 RMSE</th></tr>"
            )
            subset = results[results.station.eq(station) & results.metric.eq(metric)]
            for row in subset.sort_values("period", ascending=False).itertuples():
                period = "率定" if row.period == "calibration" else "回测"
                fields = [
                    row.nse,
                    row.kge,
                    row.pbias_pct,
                    row.rmse / scale,
                    row.reference_rmse / scale,
                    row.training_mean_rmse / scale,
                ]
                section.append(
                    f"<tr><td>{period}</td><td>{row.n}</td>"
                    + "".join(f"<td>{display(v)}</td>" for v in fields)
                    + "</tr>"
                )
            section.append(f"</table></div><small>误差单位为{unit}，偏差为正表示模拟偏高。</small>")
            test = subset[subset.period.eq("backtest")]
            if len(test):
                row = test.iloc[0]
                change = (row.rmse - row.reference_rmse) / scale
                section.append(
                    f"<p>相对原方案，回测 RMSE 变化 {change:+,.2f} {unit}。"
                    f"参数范围覆盖 {int(row.member_range_hits)}/{int(row.n)} 个回测年观测。</p>"
                )
        pages.append("".join(section) + "</section>")
    html = (
        """<!doctype html><html lang="zh-CN"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>黄河流域 · 年尺度率定与回测</title>
    <style>
    body{background:#edf3f3;color:#163342;font:15px/1.65 "Microsoft YaHei",sans-serif;
    max-width:1020px;margin:auto;padding:24px}h1{font-size:28px}h2,h3{margin:16px 0 8px}
    button{cursor:pointer;border:1px solid #cfdddf;color:#214152;background:white;
    padding:7px 14px;border-radius:6px;margin:3px;font:inherit}
    button[aria-pressed=true]{background:#006e67;color:white}
    section{background:white;border-radius:12px;padding:12px 4% 30px;margin-top:14px}
    svg{width:100%;font-size:14px;fill:#435f6e}table{width:100%;white-space:nowrap;
    border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:right;
    padding:8px;border-bottom:1px solid #dde6e7}th{background:#f4f7f8}td:first-child,
    th:first-child{text-align:left}.scroll{overflow:auto}small,span{color:#58707c}
    small{display:block;margin:5px 0 25px}h3 span{font-size:14px;font-weight:400}
    @media print{nav{display:none}section[hidden]{display:block;break-before:page}}
    aside{border-left:4px solid #b3531c;background:#fff9ee;padding:12px 18px}
    </style><body><h1>黄河流域 · 年尺度率定与回测</h1><aside>
    <b>试点结果，尚未通过全流域验证</b><br>"""
        + "，".join(summary)
        + """。</aside>
    <p>回测年份已参与过工程诊断，无法证明独立预测能力。未核实的观测留空。
    均值基准仅使用本站率定期数据，缺少基准或指标无定义时显示 —。</p>
    <nav>"""
        + "".join(buttons)
        + """</nav>
    <p><b style="color:#cf531a">● 公报观测</b>　<b style="color:#006e67">━ 冻结方案</b>　
    <span>┄ 阶段三干流河宽方案</span>　绿色范围为入选参数组的极差，不能解释为置信区间。</p>
    """
        + "".join(pages)
        + """
    <script>
    const tabs=document.querySelectorAll('button');
    function show(id){
      tabs.forEach(b=>b.setAttribute('aria-pressed',b.dataset.id===id));
      document.querySelectorAll('section').forEach(s=>s.hidden=s.id!=='s'+id);
    }
    tabs.forEach(b=>b.onclick=()=>show(b.dataset.id));show('0');
    </script></body></html>"""
    )
    (OUT / "index.html").write_text(html, encoding="utf-8")
