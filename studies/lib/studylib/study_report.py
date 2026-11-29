"""The report of a whole study run: <output>/study_report.html, written by
study.sh when the run's last step has ended, for every study (those
without a report of their own included).

It holds the study's README (what it measures and how), a link to the
study's own report where it has one, every result table (the first rows
of each, shown, and the whole linked), the figures of the results, and
the steps of the run with their times.

Usage: python -m studylib.study_report <output-dir> <study-dir> <study>
           <dataset>
"""
import base64
import html
import os
import re
import sys
import time

from studylib.live_report import (STYLE, _duration, _when, files_of,
                                  finished_steps)

ROWS = 50          # rows of each table shown


def _inline(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    return re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"<a href='\2'>\1</a>", text)


def markdown(text: str) -> str:
    """The Markdown of the READMEs as HTML: headings, paragraphs, lists,
    pipe tables, fenced code and inline code, bold and links."""
    out, para, lines, i = [], [], text.splitlines(), 0

    def flush():
        if para:
            out.append(f"<p>{_inline(' '.join(para))}</p>")
            para.clear()
    while i < len(lines):
        line = lines[i]
        if line.startswith("```"):
            flush()
            j = i + 1
            while j < len(lines) and not lines[j].startswith("```"):
                j += 1
            out.append("<pre>" + html.escape("\n".join(lines[i + 1:j]))
                       + "</pre>")
            i = j + 1
            continue
        if re.match(r"#{1,6} ", line):
            flush()
            level = min(len(line) - len(line.lstrip("#")) + 1, 6)
            out.append(f"<h{level}>{_inline(line.lstrip('#').strip())}</h{level}>")
        elif line.startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-+:?", c) for c in cells):
                    rows.append(cells)
                i += 1
            out.append("<table>" + "".join(
                "<tr>" + "".join(f"<{'th' if n == 0 else 'td'}>{_inline(c)}"
                                 f"</{'th' if n == 0 else 'td'}>" for c in r)
                + "</tr>" for n, r in enumerate(rows)) + "</table>")
            continue
        elif re.match(r"\s*([-*]|\d+\.) ", line):
            flush()
            items = []
            while i < len(lines) and re.match(r"\s*([-*]|\d+\.) ", lines[i]):
                item = re.sub(r"\s*([-*]|\d+\.) ", "", lines[i], count=1)
                i += 1
                while i < len(lines) and lines[i].startswith("  ") and \
                        not re.match(r"\s*([-*]|\d+\.) ", lines[i]):
                    item += " " + lines[i].strip()
                    i += 1
                items.append(f"<li>{_inline(item)}</li>")
            out.append("<ul>" + "".join(items) + "</ul>")
            continue
        elif not line.strip():
            flush()
        elif line.startswith("    "):
            flush()
            out.append(f"<pre>{html.escape(line[4:])}</pre>")
        else:
            para.append(line.strip())
        i += 1
    flush()
    return "\n".join(out)


def table_html(path: str) -> str:
    """The first rows of a tab-separated table."""
    esc = html.escape
    try:
        with open(path, errors="replace") as handle:
            lines = handle.readlines()
    except OSError:
        return ""
    if not lines:
        return "<p class='m'>empty</p>"
    head = lines[0].rstrip("\n").split("\t")
    body = [l.rstrip("\n").split("\t") for l in lines[1:ROWS + 1]]
    more = len(lines) - 1 - len(body)
    return ("<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in head)
            + "</tr>" + "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r)
                                + "</tr>" for r in body) + "</table>"
            + (f"<p class='m'>{more} more rows in the file</p>" if more > 0 else ""))


def image_html(path: str, rel: str) -> str:
    """A figure, embedded (PNG, SVG) so the report stands on its own."""
    if path.endswith(".svg"):
        with open(path, errors="replace") as handle:
            return f"<figure>{handle.read()}<figcaption>{html.escape(rel)}</figcaption></figure>"
    with open(path, "rb") as handle:
        data = base64.b64encode(handle.read()).decode()
    return (f"<figure><img style='max-width:100%' src='data:image/png;base64,{data}'>"
            f"<figcaption>{html.escape(rel)}</figcaption></figure>")


def page(out: str, study_dir: str, study: str, dataset: str) -> str:
    esc = html.escape
    readme = os.path.join(study_dir, "README.md")
    about = markdown(open(readme).read()) if os.path.exists(readme) else \
        "<p class='m'>no README</p>"
    reports = [p for p, _ in files_of(out, (".html",))
               if p not in ("study_report.html", "live_report.html")]
    own = "".join(f"<li><a href='{esc(p)}'>{esc(p)}</a></li>" for p in reports)
    tables = [p for p, _ in files_of(out, (".tsv",))]
    shown = "".join(
        f"<section><h2><a href='{esc(p)}'>{esc(p)}</a></h2>"
        f"{table_html(os.path.join(out, p))}</section>" for p in tables)
    figures = "".join(image_html(os.path.join(out, p), p)
                      for p, _ in files_of(out, (".png", ".svg"))[:30])
    steps = "".join(
        f"<tr><td>{esc(s)}</td><td>{_duration(b - a)}</td><td class='m'>{_when(b)}</td></tr>"
        for s, (a, b) in finished_steps(out).items())
    return (
        "<!doctype html><html><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width'>"
        f"<title>{esc(study)}</title><style>{STYLE}"
        "figure{margin:8px 0} figcaption{color:var(--m);font-size:12px}"
        "code{font-size:12px}</style></head><body>"
        f"<h1>{esc(study)}</h1><div class='m'>dataset {esc(dataset)} · "
        f"report of the run written {_when(time.time())}</div>"
        + (f"<section><h2>The study's own report</h2><ul>{own}</ul></section>"
           if own else "")
        + f"<section><h2>What the study does</h2>{about}</section>"
        + (f"<section><h2>Figures</h2>{figures}</section>" if figures else "")
        + (shown or "<section><p class='m'>no result tables</p></section>")
        + f"<section><h2>Steps of the run</h2><table>{steps}</table></section>"
        + "</body></html>\n")


def main(argv: list) -> int:
    """The final page (study_page), with the steps of the run."""
    from studylib import study_page
    out, study_dir, study, dataset = argv
    steps = list(finished_steps(out))
    text = study_page.page(out, study_dir, study, dataset, "-", steps,
                           final=True)
    study_page.write(out, "study_report.html", text)
    study_page.write(out, "live_report.html", text.replace(
        "<main>", "<main><p class='sub'>the run has ended: this is its "
        "report (study_report.html)</p>", 1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
