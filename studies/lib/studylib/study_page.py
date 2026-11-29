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


def table_html(path: str, rel: str) -> str:
    try:
        with open(path, errors="replace") as handle:
            lines = handle.readlines()
    except OSError:
        return ""
    if not lines:
        return f"<details><summary>{esc(rel)}: empty</summary></details>"
    head = lines[0].rstrip("\n").split("\t")
    body = [l.rstrip("\n").split("\t") for l in lines[1:ROWS + 1]]
    n = len(lines) - 1

    def td(c):
        return f"<td class='num'>{esc(c)}</td>" if re.fullmatch(r"-?[\d.,e+%-]+", c or "x") \
            else f"<td>{esc(c)}</td>"
    table = ("<div class='scroll'><table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in head)
             + "</tr>" + "".join("<tr>" + "".join(td(c) for c in r) + "</tr>" for r in body)
             + "</table></div>")
    more = f" · first {len(body)} shown" if n > len(body) else ""
    return (f"<details><summary><b>{esc(rel)}</b> · {n} rows{more} · "
            f"<a href='{esc(rel)}'>file</a></summary>{table}</details>")


def folded(group: list, name: str, what: str) -> str:
    """A file repeated per sample: one folded line of links."""
    each = "".join(f"<li><a href='{esc(g)}'>{esc(os.path.dirname(g))}</a></li>"
                   for g in group)
    return (f"<details><summary>{len(group)} × {esc(name)} ({what} per sample)"
            f"</summary><ul style='columns:2 22em'>{each}</ul></details>")


def tables_html(out: str) -> tuple:
    """The summary tables shown (first rows); a table repeated per
    sample as one folded line of links."""
    tables = [p for p, _ in files_of(out, (".tsv",))]
    if not tables:
        return "<p class='sub'>no result tables yet</p>", 0
    shown, repeated = [], []
    for name, group in sorted(grouped(tables).items(),
                              key=lambda x: (min(g.count("/") for g in x[1]), x[0])):
        if len(group) > 5:
            repeated.append(folded(group, name, "one"))
        else:
            shown += [table_html(os.path.join(out, g), g) for g in group]
    return "".join(shown) + "".join(repeated), len(tables)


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


def page(out: str, study_dir: str, study: str, dataset: str, running: str,
         steps: list, final: bool) -> str:
    done = finished_steps(out)
    n_done = sum(s in done for s in steps)
    reports = reports_html(out, final)
    tables, n_tables = tables_html(out)
    figures, n_figs = figures_html(out)
    readme = os.path.join(study_dir, "README.md")
    about = markdown(open(readme).read()) if os.path.exists(readme) else \
        "<p class='sub'>no README</p>"
    state = "finished" if final else (f"running: {running}" if running != "-"
                                      else "between steps")
    head = ("<!doctype html><html><head><meta charset='utf-8'>"
            + ("" if final else "<meta http-equiv='refresh' content='60'>")
            + "<meta name='viewport' content='width=device-width'>"
            f"<title>{esc(study)}</title><style>{STYLE}</style></head><body><main>")
    intro = (f"<h1>{esc(study)}</h1><p class='sub'>dataset {esc(dataset)} · {esc(state)} · "
             f"written {_when(time.time())}"
             + ("" if final else " · reloads every minute; the numbers are not final")
             + "</p>")
    body = (tiles([("steps done", f"{n_done} / {len(steps)}"),
                   ("result tables", n_tables), ("figures", n_figs)])
            + section("Progress", steps_html(out, steps, running), open_=not final)
            + section("Reports", reports)
            + section("Results", tables, sub="every table, its first rows")
            + (section("Figures", figures) if figures else "")
            + section("What the study does", about, open_=False))
    if running != "-" and not final:
        tail = log_tail(out, running, 25)
        if tail:
            body += section(f"Log of {running}", f"<pre>{esc(tail)}</pre>", open_=False)
    return head + intro + body + "</main></body></html>\n"


def write(out: str, name: str, text: str) -> None:
    path = os.path.join(out, name)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as handle:
        handle.write(text)
    os.replace(tmp, path)
