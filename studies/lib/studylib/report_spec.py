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
    bar:                        # one coloured bar: the rows by a column
      table: results/by_run.tsv
      column: outcome
      label: outcome of each run
    sections:
      - title: Results by run
        text: one or two lines
        tables: [results/by_run.tsv]
        figures: [results/site_codon_by_run.svg]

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


def tile_value(out: str, tile: dict) -> str:
    """The number a tile shows ("–" while its table is not written)."""
    rows = _rows(out, tile.get("table", ""))
    if tile.get("where"):  # "column=value": only those rows
        col, _, val = str(tile["where"]).partition("=")
        rows = [r for r in rows if r.get(col) == val]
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
