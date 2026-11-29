"""The report a study declares in its report.yaml, in the layout of the
studies' reports (residue_calls_by_trimming's): a title, tiles with the
key numbers, a bar of the outcome of each sample, a table of contents and
closed sections, each with its tables and figures.

report.yaml (in the study's folder; paths relative to the output folder):

    title: The codon at the internal priming site
    tiles:                      # key numbers, from the result tables
      - label: runs
        table: results/by_run.tsv
        value: count            # count | sum:C | mean:C | ratio:A:B
      - label: primed reads with the primer codon
        table: results/summary.tsv
        value: ratio:primer_codon:primed     # sum(A) / sum(B), a percent
        where: group=all        # optional: only the rows with column=value
                                # (several: a=x,b=y)
    bar:                        # one coloured bar: the rows by a column
      table: results/by_run.tsv
      column: outcome
      label: outcome of each run
    sections:
      - title: Results by run
        text: one or two lines
        tables: [results/by_run.tsv]
        figures: [results/site_codon_by_run.svg]
        plots:                  # bar charts drawn from the tables
          - table: results/by_run.tsv
            x: sample           # the label of each bar group
            y: [primed_reads, spanning_reads]
            where: platform=nanopore           # optional
            title: reads at the site, by run
    progress:                   # optional: progress inside each step
      trim: {done: "work/trim/*/seed*/*/trimmed.fastq.gz", total: "work/trim/*/seed*/*.sh"}
      timings: {lines: results/timings/measurements.tsv, total: 265}
    captions: {results/x.svg: legend of a figure}      # of a section
    table_captions: {results/x.tsv: legend of a table} # of a section
    (a plot's legend is its caption:; without one, legends are made from
    what is drawn; the dataset and the file are always added)
    A section without figures or plots gets a chart of its first table's
    numbers; every report has plots.

A study without report.yaml gets the generic page (study_page.py).
"""
import csv
import os

import yaml

COLOURS = ["#008300", "#1baf7a", "#86c287", "#c3dc8e", "#eda100", "#d03b3b",
           "#4d9bff", "#9a7b4f", "#b9b8b2", "#6f8796"]


def load(study_dir: str) -> dict | None:
    path = os.path.join(study_dir, "report.yaml")
    if not os.path.exists(path):
        return None
    with open(path) as handle:
        return yaml.safe_load(handle) or None


def _rows(out: str, table: str) -> list:
    path = os.path.join(out, table)
    if not os.path.exists(path):
        return []
    with open(path, newline="", errors="replace") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _num(v) -> float:
    try:
        return float(str(v).replace(",", "").rstrip("%"))
    except ValueError:
        return 0.0


def _where(rows: list, where) -> list:
    """The rows matching "col=value[,col=value...]"."""
    for cond in [c for c in str(where or "").split(",") if "=" in c]:
        col, _, val = cond.partition("=")
        rows = [r for r in rows if r.get(col.strip()) == val.strip()]
    return rows


def tile_value(out: str, tile: dict) -> str:
    """The number a tile shows ("–" while its table is not written)."""
    rows = _rows(out, tile.get("table", ""))
    rows = _where(rows, tile.get("where"))   # "col=value,...": those rows
    if not rows:
        return "–"
    kind, *cols = str(tile.get("value", "count")).split(":")
    if kind == "count":
        return f"{len(rows):,}"
    if kind == "sum":
        return f"{sum(_num(r.get(cols[0])) for r in rows):,.0f}"
    if kind == "mean":
        return f"{sum(_num(r.get(cols[0])) for r in rows) / len(rows):,.2f}"
    if kind == "ratio":
        a = sum(_num(r.get(cols[0])) for r in rows)
        b = sum(_num(r.get(cols[1])) for r in rows)
        return f"{100 * a / b:.1f}% ({a:,.0f}/{b:,.0f})" if b else "–"
    if kind == "first":
        return str(rows[0].get(cols[0], "–"))
    return "–"


def bar_html(out: str, bar: dict, esc) -> str:
    """One stacked bar of the rows by the values of a column, with its
    legend, as the outcome bar of residue_calls_by_trimming's report."""
    rows = _rows(out, bar.get("table", ""))
    if not rows:
        return ""
    counts = {}
    for r in rows:
        k = r.get(bar.get("column", ""), "") or "–"
        counts[k] = counts.get(k, 0) + 1
    total = sum(counts.values())
    order = sorted(counts.items(), key=lambda x: -x[1])
    parts = "".join(f"<span style='flex:{n};background:{COLOURS[i % len(COLOURS)]}' "
                    f"title='{esc(k)}: {n}'></span>" for i, (k, n) in enumerate(order))
    legend = " ".join(f"<span class='lg'><i style='background:{COLOURS[i % len(COLOURS)]}'>"
                      f"</i>{esc(k)} <b>{n}</b></span>" for i, (k, n) in enumerate(order))
    return (f"<div class='sub'>{esc(bar.get('label', ''))}</div>"
            f"<div class='sbar' style='display:flex;gap:2px;height:22px;"
            f"border-radius:4px;overflow:hidden'>{parts}</div>"
            f"<div class='obar sub'>{legend} · total <b>{total}</b></div>")


STYLE_EXTRA = (".lg{margin-right:12px;white-space:nowrap}"
               ".lg i{display:inline-block;width:10px;height:10px;"
               "border-radius:2px;margin-right:4px;vertical-align:-1px}")


def _label_and_numbers(rows: list, x: str | None, ys: list | None):
    """The label column and the numeric columns of a table (given, or the
    first text column and the numeric ones)."""
    if not rows:
        return None, []
    cols = list(rows[0])

    def numeric(c):
        vals = [r.get(c, "") for r in rows]
        ok = sum(1 for v in vals if _isnum(v))
        return ok >= 0.8 * len(vals) and ok > 0
    x = x or next((c for c in cols if not numeric(c)), cols[0])
    ys = ys or [c for c in cols if c != x and numeric(c)][:3]
    return x, ys


def _isnum(v) -> bool:
    try:
        float(str(v).replace(",", "").rstrip("%"))
        return True
    except ValueError:
        return False


def bars_svg(rows: list, x: str, ys: list, title: str, esc,
             limit: int = 40) -> str:
    """Horizontal bars, one group per row (label: column x), one bar per
    numeric column ys, each series scaled to its own maximum, with its
    value written beside it; an inline SVG."""
    rows = rows[:limit]
    if not rows or not ys:
        return ""
    lab_w, bar_w, row_h, bh = 230, 420, 6 + 13 * len(ys), 11
    top = 34 + 16 * ((len(ys) + 2) // 3)
    h = top + row_h * len(rows) + 10
    maxes = {y: max((abs(_num(r.get(y))) for r in rows), default=0) or 1 for y in ys}
    parts = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {lab_w + bar_w + 90} {h}' "
             f"style='max-width:100%;font:11px system-ui,sans-serif'>",
             f"<text x='0' y='14' style='font-weight:600;font-size:13px' fill='currentColor'>{esc(title)}</text>"]
    for k, y in enumerate(ys):
        cx, cy = (k % 3) * 220, 30 + 16 * (k // 3)
        parts.append(f"<rect x='{cx}' y='{cy - 9}' width='10' height='10' fill='{COLOURS[(k * 4) % len(COLOURS)]}'/>"
                     f"<text x='{cx + 14}' y='{cy}' fill='currentColor'>{esc(y)}</text>")
    for i, r in enumerate(rows):
        y0 = top + i * row_h
        parts.append(f"<text x='{lab_w - 6}' y='{y0 + row_h / 2 + 3}' text-anchor='end' "
                     f"fill='currentColor'>{esc(str(r.get(x, ''))[:34])}</text>")
        for k, y in enumerate(ys):
            v = _num(r.get(y))
            w = bar_w * abs(v) / maxes[y]
            yy = y0 + 3 + k * 13
            parts.append(f"<rect x='{lab_w}' y='{yy}' width='{w:.1f}' height='{bh}' rx='2' "
                         f"fill='{COLOURS[(k * 4) % len(COLOURS)]}'><title>{esc(y)}: {esc(str(r.get(y, '')))}</title></rect>"
                         f"<text x='{lab_w + w + 4:.1f}' y='{yy + 9}' fill='currentColor' "
                         f"style='font-size:10px'>{esc(str(r.get(y, '')))}</text>")
    parts.append("</svg>")
    return "".join(parts)


def dataset_text(out: str) -> str:
    """The dataset of an output folder: its name (run_info, else the
    folder's name) and the first sentence of its description
    (datasets/<name>/dataset.yaml)."""
    name = os.path.basename(out.rstrip("/"))
    info = os.path.join(out, "run_info", "run.tsv")
    if os.path.exists(info):
        with open(info) as handle:
            for line in handle:
                k, _, v = line.rstrip("\n").partition("\t")
                if k == "dataset_name" and v:
                    name = v
    prj = out.split("/results/")[0] if "/results/" in out else os.path.dirname(out)
    path = os.path.join(prj, "datasets", name, "dataset.yaml")
    text = ""
    if os.path.exists(path):
        try:
            with open(path) as handle:
                desc = (yaml.safe_load(handle) or {}).get("description", "")
            text = " ".join(str(desc).split()).split(". ")[0].rstrip(".")
        except (OSError, yaml.YAMLError):
            pass
    return f"{name}" + (f" ({text})" if text else "")


def plot_legend(out: str, plot: dict, x: str, ys: list) -> str:
    """The legend of a chart: its title, what is drawn, the dataset and
    the table; or the plot's own caption."""
    if plot.get("caption"):
        return f"{plot['caption']} Dataset: {dataset_text(out)}."
    rows = f", rows with {plot['where'].replace(',', ' and ')}" if plot.get("where") else ""
    return (f"{plot.get('title') or os.path.basename(plot.get('table', ''))}. "
            f"Bars: {', '.join(ys)}, for each {x}{rows}; each series is scaled to "
            f"its own maximum and its value is written beside the bar. "
            f"Dataset: {dataset_text(out)}. Table: {plot.get('table', '')}.")


def plot_html(out: str, plot: dict, esc) -> str:
    """A plot of report.yaml: table, x (label column), y (list of numeric
    columns), where (column=value), title; or a table alone (generic)."""
    rows = _rows(out, plot.get("table", ""))
    rows = _where(rows, plot.get("where"))
    ys = plot.get("y")
    ys = [ys] if isinstance(ys, str) else ys
    x, ys = _label_and_numbers(rows, plot.get("x"), ys)
    if not x or not ys:
        return ""
    svg = bars_svg(rows, x, ys, plot.get("title") or os.path.basename(plot.get("table", "")), esc)
    return (f"<div class='card'><figure>{svg}<figcaption>"
            f"{esc(plot_legend(out, plot, x, ys))}</figcaption></figure></div>") if svg else ""
