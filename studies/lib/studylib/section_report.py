"""The report of one Results section of the paper, drawn from the studies
that support it: the section's claim, its headline numbers (tiles of the
studies' report.yaml, chosen by label), a chapter per study with the
sections chosen from its report (their text, plots, figures and tables)
and a link to the study's full report, and the other studies that bear on
the claim, mentioned with a link.

A section file (code/studies/sections/<n>_<name>.yaml):

    title: The artefact in 52 public runs of other laboratories
    claim: one sentence, what the section shows
    studies:
      - study: studies/priming_site_codon        # its report.yaml
        output: results/studies/priming_site_codon/public_protocol_runs
        unit: priming_site_codon                 # its unit of the rerun
        tiles: [runs, primed reads carrying the primer codon]
        sections: [By run]
      - study: studies/scheme_detection
        output: results/studies/scheme_detection/public_protocol_runs
        unit: scheme_detection_public
        mention: the scheme chosen from the reads in the same runs

Paths of output are relative to the project folder. Usage:
python -m studylib.section_report <section.yaml> <project-dir> <out.html>
    [<units-state-dir>]
"""
import html
import json
import os
import sys
import time

import yaml

from studylib import report_spec
from studylib.study_page import (STYLE, figure_card, number_figures,
                                 number_tables, table_html)

esc = html.escape


def _unit_state(state_dir: str, unit: str) -> str:
    try:
        with open(os.path.join(state_dir, f"{unit}.json")) as handle:
            return json.load(handle).get("state", "")
    except (OSError, ValueError, TypeError):
        return ""


def _report_link(out: str, here: str) -> str:
    for name, label in (("study_report.html", "full report of the study"),
                        ("live_report.html", "live report of the study")):
        path = os.path.join(out, name)
        if os.path.exists(path):
            return f"<a href='{esc(os.path.relpath(path, here))}'>{label}</a>"
    return "<span class='sub'>no report yet</span>"


def _badge(state: str) -> str:
    kind = {"done": "ok", "running": "warn", "failed": "bad"}.get(state, "")
    return f"<span class='st {kind}'>{esc(state or 'not started')}</span>"


def chapter(entry: dict, prj: str, here: str, state_dir: str) -> tuple:
    """(title, body, tiles) of one study in the section."""
    study = report_spec.load(os.path.join(prj, "code", entry["study"])) or {}
    out = os.path.join(prj, entry["output"])
    state = _unit_state(state_dir, entry.get("unit", ""))
    title = study.get("title") or os.path.basename(entry["study"])
    tiles = [(t.get("label", ""), report_spec.tile_value(out, t))
             for t in study.get("tiles", [])
             if t.get("label") in entry.get("tiles", [])]
    parts = []
    for sec in study.get("sections", []):
        if sec.get("title") not in entry.get("sections", []):
            continue
        caps = sec.get("captions") or {}
        figs = "".join(figure_card(out, f, caps.get(f, "")) for f in sec.get("figures", []))
        figs += "".join(report_spec.plot_html(out, p, esc)
                        for p in sec.get("plots", []))
        if not figs:
            first = next((t for t in sec.get("tables", [])
                          if os.path.exists(os.path.join(out, t))), None)
            if first:
                figs = report_spec.plot_html(out, {"table": first}, esc)
        tcaps = sec.get("table_captions") or {}
        tabs = "".join(
            table_html(os.path.join(out, t), os.path.relpath(os.path.join(out, t), here),
                       title=t, caption=tcaps.get(t, ""), out=out)
            for t in sec.get("tables", []) if os.path.exists(os.path.join(out, t)))
        text = f"<p class='sub'>{esc(sec['text'])}</p>" if sec.get("text") else ""
        parts.append(f"<h3>{esc(sec['title'])}</h3>{text}"
                     + (f"<div class='cols'>{figs}</div>" if figs else "") + tabs)
    body = (f"<p class='sub'>{_badge(state)} · {esc(entry['output'])} · "
            f"{_report_link(out, here)}</p>"
            + ("".join(parts) or "<p class='sub'>not written yet</p>"))
    return title, body, tiles


def page(spec: dict, prj: str, here: str, state_dir: str) -> str:
    chapters, tiles, mentions = [], [], []
    for entry in spec.get("studies", []):
        if entry.get("mention"):
            out = os.path.join(prj, entry["output"])
            state = _unit_state(state_dir, entry.get("unit", ""))
            mentions.append(f"<li>{esc(entry['mention'])} · {_badge(state)} · "
                            f"{_report_link(out, here)}</li>")
            continue
        title, body, t = chapter(entry, prj, here, state_dir)
        chapters.append((title, body))
        tiles += t
    ids = [f"s{i}" for i in range(len(chapters))]
    toc = " · ".join(f"<a href='#{i}'>{esc(t)}</a>" for (t, _), i in zip(chapters, ids))
    sections = "".join(
        f"<details class='sec' id='{i}' open><summary><h2>{esc(t)}</h2></summary>{b}</details>"
        for (t, b), i in zip(chapters, ids))
    if mentions:
        sections += ("<details class='sec' open><summary><h2>Also in the studies</h2>"
                     f"</summary><ul>{''.join(mentions)}</ul></details>")
    tile_html = "<div class='tiles'>" + "".join(
        f"<div class='tile'><b>{esc(v)}</b><span>{esc(k)}</span></div>"
        for k, v in tiles) + "</div>" if tiles else ""
    return ("<!doctype html><html><head><meta charset='utf-8'>"
            "<meta http-equiv='refresh' content='300'>"
            "<meta name='viewport' content='width=device-width'>"
            f"<title>{esc(spec.get('title', ''))}</title><style>{STYLE}"
            f"{report_spec.STYLE_EXTRA}.tlegend{{color:var(--ink2);font-size:.85em;margin:2px 0 6px}}"
            "</style></head><body><main>"
            f"<h1>{esc(spec.get('title', ''))}</h1>"
            f"<p class='sub'>a section of the paper · written "
            f"{time.strftime('%Y-%m-%d %H:%M')} · reloads every 5 minutes; "
            "numbers of studies not done are not final</p>"
            + (f"<p>{esc(spec['claim'])}</p>" if spec.get("claim") else "")
            + f"<p class='toc'>{toc}</p>{tile_html}{number_tables(number_figures(sections))}</main></body></html>\n")


def main(argv: list) -> int:
    spec_path, prj, out = argv[:3]
    state_dir = argv[3] if len(argv) > 3 else os.path.join(prj, "rerun", "state", "units")
    with open(spec_path) as handle:
        spec = yaml.safe_load(handle)
    here = os.path.dirname(os.path.abspath(out))
    os.makedirs(here, exist_ok=True)
    text = page(spec, prj, here, state_dir)
    tmp = f"{out}.{os.getpid()}.tmp"
    with open(tmp, "w") as handle:
        handle.write(text)
    os.replace(tmp, out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
