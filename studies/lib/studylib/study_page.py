"""The page of a study run, live or final, in the style of the studies'
reports (report_style.css, that of residue_calls_by_trimming's report).

One page for both: while a step runs it is the live report
(<output>/live_report.html, reloading itself), at the end the report of
the whole study (<output>/study_report.html). In foldable sections: the
progress of the steps, the reports (per folder, a report repeated per
sample folded into one line), the result tables (each shown, its first
rows, folded), the figures, what the study does (its README) and, while a
step runs, the end of its log.
"""
import base64
import html
import os
import re
import time

from studylib.live_report import (_duration, _when, files_of,
                                  finished_steps, log_tail, rows_of)
from studylib.study_report import markdown

STYLE = open(os.path.join(os.path.dirname(__file__),
                          "report_style.css")).read()
ROWS = 25            # rows of each table shown
esc = html.escape


def section(title: str, body: str, open_: bool = True, sub: str = "") -> str:
    return (f"<details class='sec'{' open' if open_ else ''}><summary>"
            f"<h2>{esc(title)}</h2>{f' <span class=sub>{esc(sub)}</span>' if sub else ''}"
            f"</summary>{body}</details>")


def tiles(items: list) -> str:
    return "<div class='tiles'>" + "".join(
        f"<div class='tile'><b>{esc(str(v))}</b><span>{esc(k)}</span></div>"
        for k, v in items) + "</div>"


def steps_html(out: str, steps: list, running: str) -> str:
    done = finished_steps(out)
    log = os.path.join(out, "logs", f"{running}.log")
    since = os.path.getmtime(log) if running != "-" and os.path.exists(log) else 0
    rows = []
    for s in steps:
        if s == running:
            st = "<span class='st warn'>running</span>"
            when = f"since {_when(since)}" if since else ""
        elif s in done:
            a, b = done[s]
            st, when = "<span class='st ok'>done</span>", f"{_duration(b - a)}, {_when(b)}"
        else:
            st, when = "<span class='st'>to do</span>", ""
        rows.append(f"<tr><td>{esc(s)}</td><td>{st}</td><td class='sub'>{esc(when)}</td></tr>")
    return f"<div class='scroll'><table>{''.join(rows)}</table></div>"


def grouped(paths: list) -> dict:
    """folder group -> paths: a report repeated per sample (one name in
    many folders) under its name, the others under their folder."""
    by_name = {}
    for p in paths:
        key = re.sub(r"^.*?/(?=[^/]+/[^/]+$)", "", p) if p.count("/") >= 2 else p
        by_name.setdefault(key, []).append(p)
    return by_name


def reports_html(out: str, final: bool) -> str:
    paths = [p for p, _ in files_of(out, (".html",))
             if p not in ("live_report.html", "study_report.html")]
    if not paths:
        return "<p class='sub'>no HTML report yet</p>"
    lines = []
    for name, group in sorted(grouped(paths).items(),
                              key=lambda x: (min(g.count("/") for g in x[1]), x[0])):
        if len(group) > 5:
            each = "".join(f"<li><a href='{esc(g)}'>{esc(os.path.dirname(os.path.dirname(g)) or g)}</a></li>"
                           for g in group)
            lines.append(f"<li><details><summary>{len(group)} × {esc(name)} "
                         f"(one per sample)</summary><ul style='columns:2 22em'>{each}</ul>"
                         f"</details></li>")
        else:
            lines += [f"<li><a href='{esc(g)}'><b>{esc(g)}</b></a></li>" for g in group]
    return f"<ul>{''.join(lines)}</ul>"


SHOWN = 12           # rows of a table shown before folding the rest
NUM = re.compile(r"-?\d+(\.\d+)?([eE][-+]?\d+)?%?")


def _number(text: str):
    t = (text or "").replace(",", "")
    return float(t.rstrip("%")) if NUM.fullmatch(t) else None


def _rows_html(head: list, body: list) -> str:
    """Rows with each numeric column drawn as bars inside its cells."""
    cols = list(zip(*body)) if body else []
    scale = []
    for col in cols:
        vals = [v for v in (_number(c) for c in col) if v is not None]
        top = max((abs(v) for v in vals), default=0)
        numeric = vals and len(vals) >= 0.8 * len(col) and top > 0
        scale.append(top if numeric else None)

    def td(c, k):
        top = scale[k] if k < len(scale) else None
        v = _number(c)
        if top is None or v is None:
            return f"<td>{esc(c)}</td>"
        w = int(100 * abs(v) / top)
        colour = "var(--primary)" if v >= 0 else "var(--accent)"
        return (f"<td class='num' style='background:linear-gradient(90deg,"
                f"color-mix(in srgb,{colour} 24%,transparent) {w}%,transparent {w}%)'>"
                f"{esc(c)}</td>")
    return "".join("<tr>" + "".join(td(c, k) for k, c in enumerate(r)) + "</tr>"
                   for r in body)


def table_legend(out: str, rel: str, n: int, head: list, caption: str = "") -> str:
    """The legend of a table: its caption (report.yaml table_captions),
    else its name, rows and first columns; the dataset and the file."""
    from studylib import report_spec
    if not caption:
        name = os.path.splitext(os.path.basename(rel))[0].replace("_", " ")
        cols = ", ".join(head[:6]) + (", ..." if len(head) > 6 else "")
        caption = f"{name[:1].upper()}{name[1:]}: {n} rows; columns {cols}."
    return f"{caption} Dataset: {report_spec.dataset_text(out)}. File: {rel}."


def number_tables(text: str) -> str:
    """Table 1, 2, ... before each table legend of a page."""
    parts = text.split("<p class='tlegend'>")
    return parts[0] + "".join(f"<p class='tlegend'><b>Table {i}.</b> {part}"
                              for i, part in enumerate(parts[1:], 1))


def table_html(path: str, rel: str, title: str = "", caption: str = "",
               out: str = "") -> str:
    try:
        with open(path, errors="replace") as handle:
            lines = [l.rstrip("\r\n") for l in handle.readlines()]
    except OSError:
        return ""
    name = f"<h3>{esc(title or rel)} <span class='sub'>· <a href='{esc(rel)}'>file</a></span></h3>"
    if len(lines) < 2:
        return f"<div class='card'>{name}<p class='sub'>empty</p></div>"
    head = lines[0].split("\t")
    body = [l.split("\t") for l in lines[1:301]]
    n = len(lines) - 1
    th = "<tr>" + "".join(f"<th>{esc(h)}</th>" for h in head) + "</tr>"
    first = f"<div class='scroll'><table>{th}{_rows_html(head, body[:SHOWN])}</table></div>"
    rest = ""
    if n > SHOWN:
        shown = min(n, 300)
        rest = (f"<details><summary>all {n} rows"
                + (f" (first {shown} here, the rest in the file)" if n > shown else "")
                + f"</summary><div class='scroll'><table>{th}{_rows_html(head, body)}"
                  "</table></div></details>")
    legend = (f"<p class='tlegend'>{esc(table_legend(out, title or rel, n, head, caption))}</p>"
              if out else "")
    return f"<div class='card'>{name}{legend}{first}{rest}</div>"


def folded(group: list, name: str, what: str) -> str:
    """A file repeated per sample: one folded line of links."""
    each = "".join(f"<li><a href='{esc(g)}'>{esc(os.path.dirname(g))}</a></li>"
                   for g in group)
    return (f"<details><summary>{len(group)} × {esc(name)} ({what} per sample)"
            f"</summary><ul style='columns:2 22em'>{each}</ul></details>")


def tables_html(out: str, skip=()) -> tuple:
    """The summary tables, open (the first ones), each with bars in its
    numeric columns; a table repeated per sample as one folded line."""
    tables = [p for p, _ in files_of(out, (".tsv",)) if p not in skip]
    if not tables:
        return "<p class='sub'>no other result tables</p>", 0
    shown, repeated = [], []
    for name, group in sorted(grouped(tables).items(),
                              key=lambda x: (min(g.count("/") for g in x[1]), x[0])):
        if len(group) > 5:
            repeated.append(folded(group, name, "one"))
        else:
            shown += [table_html(os.path.join(out, g), g, out=out) for g in group]
    body = "".join(shown[:10])
    if len(shown) > 10:
        body += (f"<details><summary>{len(shown) - 10} more tables</summary>"
                 + "".join(shown[10:]) + "</details>")
    return body + "".join(repeated), len(tables)


def figures_html(out: str) -> tuple:
    """The summary figures embedded (at most 12); a figure repeated per
    sample as one folded line of links."""
    figs = [p for p, _ in files_of(out, (".png", ".svg"))]
    cards, repeated = [], []
    for name, group in sorted(grouped(figs).items()):
        if len(group) > 5:
            repeated.append(folded(group, name, "one"))
            continue
        for p in group:
            if len(cards) >= 12:
                repeated.append(f"<p><a href='{esc(p)}'>{esc(p)}</a></p>")
                continue
            path = os.path.join(out, p)
            if p.endswith(".svg"):
                with open(path, errors="replace") as handle:
                    img = handle.read()
            else:
                with open(path, "rb") as handle:
                    img = ("<img src='data:image/png;base64,"
                           f"{base64.b64encode(handle.read()).decode()}'>")
            cards.append(f"<div class='card'><figure>{img}<figcaption>{esc(p)}"
                         "</figcaption></figure></div>")
    body = (f"<div class='cols'>{''.join(cards)}</div>" if cards else "") + "".join(repeated)
    return body, len(figs)


def _about(readme: str) -> str:
    """The README, whole (the Methods section, closed)."""
    if not os.path.exists(readme):
        return "<p class='sub'>no README</p>"
    return markdown(open(readme).read())


def _lead(readme: str) -> str:
    """The first paragraph of the README: the line under the title."""
    if not os.path.exists(readme):
        return ""
    paras = re.split(r"\n\s*\n", open(readme).read().strip())
    lead = [p for p in paras if not p.lstrip().startswith(("#", "|", "-", "`"))][:1]
    return html.unescape(re.sub(r"<.*?>", "", markdown(lead[0]))) if lead else ""


def step_count(out: str, spec: dict) -> tuple | None:
    """(done, total) of a step from report.yaml's progress: done is a glob
    of the files the step leaves (or lines: a table, its rows counted),
    total a number or a glob counted."""
    import glob as globmod

    def count(pattern):
        if isinstance(pattern, (int, float)):
            return float(pattern)
        return float(len(globmod.glob(os.path.join(out, pattern))))
    if not spec:
        return None
    if "lines" in spec:
        path = os.path.join(out, spec["lines"])
        done = float(rows_of(path) or 0) if os.path.exists(path) else 0.0
    else:
        done = count(spec.get("done", ""))
    total = count(spec.get("total", 0))
    return (done, total) if total else None


def progress_bars(out: str, steps: list, running: str, spec: dict | None = None) -> str:
    """One bar per step, as the progress of residue_calls_by_trimming's
    report: done (full), running (half, amber), to do (empty)."""
    done = finished_steps(out)
    log = os.path.join(out, "logs", f"{running}.log")
    since = os.path.getmtime(log) if running != "-" and os.path.exists(log) else 0
    rows = []
    for s in steps:
        counted = step_count(out, (spec or {}).get(s))
        if s in done and s != running:
            a, b = done[s]
            w, colour, note = 100, "var(--ok)", f"{_duration(b - a)} · {_when(b)}"
        elif s == running:
            w, colour = 50, "var(--warn)"
            note = f"running since {_when(since)}" if since else "running"
            if counted:
                w = min(100, int(100 * counted[0] / counted[1]))
                note = f"{counted[0]:,.0f} of {counted[1]:,.0f} · " + note
        else:
            w, colour, note = 0, "var(--grid)", "to do"
        rows.append(f"<div class='pbar'><span class='pname'>{esc(s)}</span>"
                    f"<span style='background:var(--nabg);border-radius:4px;height:12px'>"
                    f"<span style='display:block;width:{w}%;height:12px;border-radius:4px;"
                    f"background:{colour}'></span></span><span class='sub'>{esc(note)}</span></div>")
    return "".join(rows)


def figure_legend(out: str, p: str, caption: str = "") -> str:
    """The legend of a study's own figure: its caption (report.yaml), else
    its name, with the dataset and the file."""
    from studylib import report_spec
    name = os.path.splitext(os.path.basename(p))[0].replace("_", " ")
    head = caption or f"{name[:1].upper()}{name[1:]}."
    return f"{head} Dataset: {report_spec.dataset_text(out)}. File: {p}."


def number_figures(text: str) -> str:
    """Figure 1, 2, ... before each legend of a page."""
    parts = text.split("<figcaption>")
    return parts[0] + "".join(f"<figcaption><b>Figure {i}.</b> {part}"
                              for i, part in enumerate(parts[1:], 1))


def figure_card(out: str, p: str, caption: str = "") -> str:
    path = os.path.join(out, p)
    if not os.path.exists(path):
        return ""
    if p.endswith(".svg"):
        with open(path, errors="replace") as handle:
            img = handle.read()
    else:
        with open(path, "rb") as handle:
            img = f"<img src='data:image/png;base64,{base64.b64encode(handle.read()).decode()}'>"
    return (f"<div class='card'><figure>{img}<figcaption>"
            f"{esc(figure_legend(out, p, caption))}</figcaption></figure></div>")


def page(out: str, study_dir: str, study: str, dataset: str, running: str,
         steps: list, final: bool) -> str:
    from studylib import report_spec
    spec = report_spec.load(study_dir) or {}
    readme = os.path.join(study_dir, "README.md")
    done = finished_steps(out)
    n_done = sum(s in done for s in steps)
    claimed = set()
    sections = []            # (title, body, open)

    sections.append(("Progress", progress_bars(out, steps, running,
                                               spec.get("progress")), not final))
    for sec in spec.get("sections", []):
        caps = sec.get("captions") or {}
        figs = "".join(figure_card(out, f, caps.get(f, "")) for f in sec.get("figures", []))
        figs += "".join(report_spec.plot_html(out, pl, esc) for pl in sec.get("plots", []))
        if not figs:            # every section with tables has a chart
            first = next((t for t in sec.get("tables", [])
                          if os.path.exists(os.path.join(out, t))), None)
            if first:
                figs = report_spec.plot_html(out, {"table": first}, esc)
        tcaps = sec.get("table_captions") or {}
        tabs = "".join(table_html(os.path.join(out, t), t, caption=tcaps.get(t, ""), out=out)
                       for t in sec.get("tables", []) if os.path.exists(os.path.join(out, t)))
        claimed.update(sec.get("figures", []) + sec.get("tables", []))
        text = f"<p class='sub'>{esc(sec['text'])}</p>" if sec.get("text") else ""
        body = text + (f"<div class='cols'>{figs}</div>" if figs else "") + tabs
        sections.append((sec["title"], body or "<p class='sub'>not written yet</p>", False))
    if not spec:                # charts of the summary tables
        auto = [p for p, _ in files_of(out, (".tsv",)) if p.count("/") <= 1][:6]
        charts = "".join(report_spec.plot_html(out, {"table": t}, esc) for t in auto)
        if charts:
            sections.append(("Charts", f"<div class='cols'>{charts}</div>", False))
    figs = [p for p, _ in files_of(out, (".png", ".svg")) if p not in claimed]
    single = [p for name, g in grouped(figs).items() if len(g) <= 5 for p in g][:12]
    repeated = [folded(g, name, "one") for name, g in grouped(figs).items() if len(g) > 5]
    if single or repeated:
        sections.append(("Plots", (f"<div class='cols'>{''.join(figure_card(out, p) for p in single)}</div>"
                                   if single else "") + "".join(repeated), False))
    tables, n_tables = tables_html(out, skip=claimed)
    if n_tables:                # (empty sections are left out)
        sections.append(("Results" if not spec else "Other results", tables, False))
    if [p for p, _ in files_of(out, (".html",))
            if p not in ("live_report.html", "study_report.html")]:
        sections.append(("Reports", reports_html(out, final), False))
    if os.path.exists(readme):
        sections.append(("Methods", _about(readme), False))

    title = spec.get("title") or study.replace("_", " ")
    tiles_ = [(t.get("label", ""), report_spec.tile_value(out, t))
              for t in spec.get("tiles", [])] or [("result tables", n_tables),
                                                 ("plots", len(figs))]
    tiles_.append(("steps done", f"{n_done} / {len(steps)}"))
    bar = report_spec.bar_html(out, spec["bar"], esc) if spec.get("bar") else ""
    ids = [re.sub(r"\W+", "-", t.lower()).strip("-") for t, _, _ in sections]
    toc = " · ".join(f"<a href='#{i}'>{esc(t)}</a>" for (t, _, _), i in zip(sections, ids))
    if final:
        state = "finished"
    elif running != "-":
        state = f"running: {running}"
    elif n_done < len(steps):
        state = f"stopped, not finished ({n_done} of {len(steps)} steps done)"
    else:
        state = "between steps"
    body = "".join(
        f"<details class='sec' id='{i}'{' open' if o else ''}><summary><h2>{esc(t)}</h2>"
        f"</summary>{b}</details>" for (t, b, o), i in zip(sections, ids))
    return ("<!doctype html><html><head><meta charset='utf-8'>"
            + ("" if final else "<meta http-equiv='refresh' content='60'>")
            + "<meta name='viewport' content='width=device-width'>"
            f"<title>{esc(title)}</title><style>{STYLE}{report_spec.STYLE_EXTRA}"
            ".tlegend{color:var(--ink2);font-size:.85em;margin:2px 0 6px}</style>"
            "</head><body><main>"
            f"<h1>{esc(title)}</h1>"
            f"<p class='sub'>{esc(study)} · {esc(dataset)} · {esc(state)} · written "
            f"{_when(time.time())}{'' if final else ' · reloads every minute; the numbers are not final'}</p>"
            + (f"<p class='sub'>{esc(_lead(readme))}</p>" if _lead(readme) else "")
            + f"<p class='toc'>{toc}</p>"
            + tiles(tiles_) + bar + number_tables(number_figures(body)) + "</main></body></html>\n")


def write(out: str, name: str, text: str) -> None:
    path = os.path.join(out, name)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as handle:
        handle.write(text)
    os.replace(tmp, path)
