"""Standalone HTML and JSON for retrospective prediction studies."""

from __future__ import annotations

from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory

from ..validation import save_json


_STYLE = """
:root{--ink:#142f32;--muted:#516465;--rule:#cad2cc;--paper:#f9f8f1;--green:#00755f;--rust:#a63d21}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:16px/1.5 "Segoe UI",sans-serif}
main{max-width:1120px;margin:auto;padding:0 36px 48px}
a{color:inherit;text-underline-offset:4px}
header,nav,.row,.heading,.axis,footer{display:flex;align-items:center;justify-content:space-between;gap:20px}
header{border-bottom:2px solid;padding:26px 0 16px}
header strong{font:bold 20px Georgia,serif;letter-spacing:-.5px}
header strong:before{display:inline-block;content:"";width:22px;height:16px;margin-right:9px;
 background:repeating-linear-gradient(110deg,var(--green) 0 3px,transparent 3px 6px)}
small,nav,dt,th,.badge,.axis,summary,footer{font:600 12px/1.5 "Consolas",monospace;letter-spacing:.035em}
small,dt,th,.badge{text-transform:uppercase}
small,dt,th,.axis,footer{color:var(--muted)}
h1,h2{font:normal 60px/1.03 Georgia,serif;letter-spacing:-.045em;margin:.75em 0 .25em}
h2{font-size:clamp(29px,3.4vw,42px);margin:8px 0 0}
p{max-width:76ch;margin:.65em 0;color:var(--muted)}
.intro{font-size:18px;max-width:67ch}
nav{flex-wrap:wrap;justify-content:flex-start;margin:28px 0 36px}
nav a{color:var(--green)}
article{border-top:2px solid;padding:28px 0 40px;break-inside:avoid}
.heading{align-items:flex-start}
.badge{color:var(--green);border:1px solid currentColor;padding:5px 10px;white-space:nowrap}
dl{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:28px 0 24px}
dl div{border-top:1px solid var(--rule);padding-top:10px}
dd{font:normal 32px Georgia,serif;letter-spacing:-.03em;margin:2px 0}
.lead{color:var(--ink);font-size:18px;max-width:none;border-left:3px solid var(--green);padding-left:14px}
.plot{margin:25px 0 6px}
.row{padding:13px 0;border-top:1px solid var(--rule);font-variant-numeric:tabular-nums}
.label,.axis>span:first-child{width:24%;overflow-wrap:anywhere}
.label strong{display:block}
.label>span{font-size:13px;color:var(--muted)}
.cohort-name,h2,nav a{white-space:pre-wrap;overflow-wrap:anywhere}
.track,.scale{flex:1;position:relative}
.scale{display:flex;justify-content:space-between;font-size:11px}
.track{height:28px;background:linear-gradient(90deg,#f4e8db 50%,#e0eee7 50%)}
.track:before{position:absolute;content:"";background:#71817e;top:-4px;bottom:-4px;width:1px;left:50%}
.line{height:3px;position:absolute;top:13px;background:currentColor}
.dot{height:13px;width:13px;position:absolute;top:8px;transform:translateX(-50%);background:currentColor;border-radius:50%}
.pos{color:var(--green)}.neg{color:var(--rust)}.zero{color:var(--ink)}
.estimate,.axis>span:last-child{width:24%;text-align:right}
.estimate{font:15px "Consolas",monospace}
.estimate b{font-size:18px}
.note{font-size:14px;max-width:none}
details{margin-top:18px}
summary{cursor:pointer;color:var(--green);padding:10px 0}
.scroll{overflow:auto}
table{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
td,th{padding:9px 10px;text-align:right;border-bottom:1px solid var(--rule)}
td:first-child,th:first-child{text-align:left;padding-left:0}
code{overflow-wrap:anywhere;font:13px "Consolas",monospace}
footer{border-top:2px solid var(--ink);padding:20px 0}
#methods{border-top:1px solid var(--rule);padding:20px 0 26px}
#methods p{max-width:90ch}
@media(max-width:720px){
 main{padding:0 18px 28px}h1{font-size:43px}h2{font-size:30px}
 .heading,nav{align-items:flex-start;flex-direction:column;gap:12px}
 dl{grid-template-columns:1fr 1fr}dd{font-size:26px}
 .row{display:grid;grid-template-columns:1fr auto;gap:10px}
 .label,.estimate{width:auto}.track{grid-column:1/3;grid-row:2}
 .axis>span:first-child,.axis>span:last-child{display:none}
 header small{font-size:10px;text-align:right}.estimate{font-size:12px}
}
@media print{body{background:white;font-size:11pt;print-color-adjust:exact}main{padding:0}
 nav,footer a{display:none}article{break-inside:avoid}.estimate{font-size:11px}h1{font-size:34px}}
"""


def _signed(number):
    return f"{number:+.3f}" if abs(number) >= 0.0005 or number == 0 else f"{number:+.2g}"


def _plot_row(label, row, extent):
    gain = row["gain"]
    interval = row["interval_95"]
    color = "pos" if gain > 0 else "neg" if gain < 0 else "zero"

    def position(value):
        return 50 + 47 * value / extent

    line, bounds = "", "One cluster"
    if interval:
        low, high = interval
        line = (f'<i class="line" style="left:{position(low):.3f}%;'
                f'width:{position(high) - position(low):.3f}%"></i>')
        bounds = f"[{_signed(low)}, {_signed(high)}]"
    return f"""<div class="row">
    <div class="label"><strong>{label}</strong><span>{row['records']:,} records · {row['clusters']:,} clusters</span></div>
    <div aria-hidden="true" class="track {color}">{line}<i class="dot" style="left:{position(gain):.3f}%"></i></div>
    <div class="estimate"><b class="{color}">{_signed(gain)}</b><br>{bounds}</div></div>"""


def _study(index, study):
    overall = study["overall"]
    columns = study["columns"]
    metric = escape(study["metric"])
    rows = [("All test records", overall)]
    for cohort_row in study["cohorts"]:
        name = escape(cohort_row["name"])
        rows.append((f'<span class="cohort-name">Cohort · {name}</span>', cohort_row))
    extent = max(abs(x) for _, row in rows for x in [row["gain"], *(row["interval_95"] or [])]) or 1
    chart = "".join(_plot_row(label, row, extent) for label, row in rows)
    table = "".join(
        f"<tr><td>{name}</td><td>{r['model_loss']:.3f}</td><td>{r['baseline_loss']:.3f}</td>"
        f"<td>{_signed(r['gain'])}</td><td>{_signed(r['equal_cluster_gain'])}</td>"
        f"<td>{r['largest_cluster']/r['records']:.1%}</td></tr>" for name, r in rows)
    baseline = (f"Predictions from <code>{escape(columns['baseline'])}</code>"
                if columns["baseline"] else f"Training mean of {study['training_mean']:.4g}")
    column_details = " · ".join(
        f"{escape(field.capitalize())} column <code>{escape(name)}</code>"
        for field, name in columns.items() if name is not None
    )
    heading = study.get("cohort_title", columns["cohort"])
    cohort = f" · Grouped by {escape(heading)}" if heading else ""
    messages = {
        "model": "The full 95% interval favors the model on these test records.",
        "baseline": "The full 95% interval favors the baseline on these test records.",
        "uncertain": "The interval includes zero. The data leave the overall advantage uncertain.",
        "one_cluster": "Only one test cluster is available. There is no interval for transfer to other clusters.",
    }
    notices = []
    for name, row in rows:
        if row["gain"] * overall["gain"] < 0:
            notices.append(f"The observed gain changes sign for <b>{name}</b> compared with the overall result.")
        if row["gain"] * row["equal_cluster_gain"] < 0:
            notices.append(f"Giving each cluster equal weight changes the sign of the gain for <b>{name}</b>.")
        if row["largest_cluster"] > row["records"] / 2 and row["clusters"] > 1:
            share = row["largest_cluster"] / row["records"]
            notices.append(f"One cluster accounts for {share:.1%} of the records in <b>{name}</b>.")
        if row["clusters"] == 1:
            notices.append(f"Only one cluster contributes to <b>{name}</b>. No interval can be estimated.")
    notes = " ".join(notices)
    return f"""<article id="study{index}">
    <div class="heading"><div><small>Study {index:02d}{cohort}</small><h2>{escape(study['title'])}</h2></div>
    <span class="badge">{metric}</span></div>
    <dl><div><dt>Test records</dt><dd>{overall['records']:,}</dd></div>
    <div><dt>Clusters</dt><dd>{overall['clusters']:,}</dd></div>
    <div><dt>Model error</dt><dd>{overall['model_loss']:.3f}</dd></div>
    <div><dt>Baseline error</dt><dd>{overall['baseline_loss']:.3f}</dd></div></dl>
    <p class="lead">{messages[overall['direction']]}</p>
    <p class="note">Baseline · {baseline} &nbsp; / &nbsp; Resampling unit · {escape(study.get("cluster_title", columns["cluster"]))}</p>
    <div class="plot"><div class="axis"><span>Test cohort</span>
    <span class="scale"><span>Baseline better</span><span>Model better</span></span><span>Gain · 95% interval</span></div>
    {chart}</div>
    <p class="note">{notes}</p>
    <details open><summary>Weighting and error breakdown</summary>
    <div class="scroll"><table><thead><tr><th>Cohort</th><th>Model</th><th>Baseline</th>
    <th>Record gain</th><th>Cluster gain</th><th>Largest share</th></tr></thead><tbody>{table}</tbody></table></div>
    </details>
    <details><summary>Study provenance</summary>
    <p>{study['training_records']:,} training records · {study['bootstrap_draws']:,} draws · Seed {study['seed']}</p>
    <p>Proteinwork {escape(study['proteinwork_version'])} · NumPy {escape(study['numpy_version'])}</p>
    <p>{column_details}</p>
    <p>Input SHA256 <code>{escape(study['file_sha256'])}</code></p></details></article>"""


def render_report(studies):
    """Render a portable comparison without loading external assets."""
    if not studies:
        raise ValueError("At least one evaluation is required")
    links = "".join(f'<a href="#study{i}">{i:02d} · {escape(s["title"])}</a>'
                    for i, s in enumerate(studies, 1))
    content = "".join(_study(i, s) for i, s in enumerate(studies, 1))
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>Proteinwork | Prediction review</title><style>{_STYLE}</style></head>
    <body><main><header id="top"><strong>Proteinwork</strong><small>Prediction review · {len(studies):02d}</small></header>
    <h1>Does the model<br>beat the baseline?</h1>
    <p class="intro">Each point shows how much error the model saved on test records.
    Positive values favor the model. The line shows the 95% interval from resampling whole clusters.</p>
    <nav>{links}<a href="#methods">Reading the results</a></nav>{content}
    <section id="methods"><small>Reading the results</small>
    <p>Gain equals baseline error minus model error. Each study uses its own scale.
    RMSE measures error in the original outcome units. The Brier score measures mean squared error of binary probabilities.</p>
    <p>Record gain counts each observation equally. Cluster gain averages squared errors within each cluster,
    then gives every cluster equal weight before computing the metric. Largest share is the fraction of records in the biggest cluster.</p>
    <p>The paired bootstrap draws test clusters with replacement and keeps the baseline and predictions fixed.
    Intervals use the 2.5 and 97.5 percentiles of record gain. They assume independent clusters.
    Small or uneven clusters can make estimates unstable. Cohorts may share clusters. Their intervals are descriptive
    and do not test differences between cohorts.</p></section>
    <footer><span>Proteinwork · Retrospective evaluation</span><a href="#top">Back to top</a></footer></main></body></html>"""


def write_report(studies, output):
    """Save the complete report together, preserving previous evaluations."""
    directory = Path(output)
    if directory.exists():
        raise ValueError("Report output already exists")
    page = render_report(studies)
    directory.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory.parent) as temp:
        staged = Path(temp) / "report"
        staged.mkdir()
        save_json(staged / "report.json", {"studies": studies})
        (staged / "report.html").write_text(page, encoding="utf-8")
        staged.rename(directory)
    return directory / "report.html"
