"""The live report of a study run: <output>/live_report.html, written by
study.sh when each step starts and ends, and every minute while a step
runs, so that any study can be followed while it works.

It shows the steps of this run (done with their time, running, to do),
the result tables written so far (rows, time), the HTML reports in the
output folder, and the last lines of the running step's log. A study's
own report, where it has one, is linked from it.

Usage: python -m studylib.live_report <output-dir> <study-dir> <study>
           <dataset> <running-step or -> <step> ...
"""
import csv
import html
import os
import sys
import time

SKIP_DIRS = {"work", "logs", "previous_results", "run_info", "irma",
             "intermediate"}


def _when(epoch: float) -> str:
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(epoch))


def _iso_seconds(text: str) -> float:
    """Seconds since the epoch of an ISO time as `date -Iseconds` writes."""
    try:
        return time.mktime(time.strptime(text[:19], "%Y-%m-%dT%H:%M:%S"))
    except ValueError:
        return 0.0


def _duration(seconds: float) -> str:
    seconds = int(seconds)
    if seconds < 90:
        return f"{seconds} s"
    if seconds < 5400:
        return f"{seconds // 60} min"
    return f"{seconds / 3600:.1f} h"


def finished_steps(out: str) -> dict:
    """step -> (started, finished) of the last run of each step."""
    path = os.path.join(out, "run_info", "steps.tsv")
    done = {}
    if os.path.exists(path):
        with open(path) as handle:
            for row in csv.reader(handle, delimiter="\t"):
                if len(row) >= 3:
                    done[row[0]] = (_iso_seconds(row[1]), _iso_seconds(row[2]))
    return done


def files_of(out: str, suffixes: tuple) -> list:
    """(path relative to <out>, modification time) of the files with these
    suffixes, not in work, logs or the previous results."""
    found = []
    for here, dirs, files in os.walk(out):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for name in sorted(files):
            if name.endswith(suffixes) and name != "live_report.html":
                path = os.path.join(here, name)
                found.append((os.path.relpath(path, out),
                              os.path.getmtime(path)))
    return found


def rows_of(path: str) -> str:
    try:
        with open(path, errors="replace") as handle:
            return str(max(sum(1 for _ in handle) - 1, 0))
    except OSError:
        return ""


def log_tail(out: str, step: str, lines: int = 15) -> str:
    path = os.path.join(out, "logs", f"{step}.log")
    try:
        with open(path, errors="replace") as handle:
            return "".join(handle.readlines()[-lines:])
    except OSError:
        return ""


STYLE = """
:root { --bg:#f6f7f9; --card:#fff; --fg:#1d1d1f; --m:#6b7280; --l:#e5e7eb;
  --a:#1d4ed8; --done:#15803d; --run:#7c3aed; }
@media (prefers-color-scheme: dark) { :root { --bg:#111317; --card:#181b20;
  --fg:#e8e9ed; --m:#9aa0aa; --l:#2b3038; --a:#60a5fa; --done:#4ade80;
  --run:#c4b5fd; } }
body { background:var(--bg); color:var(--fg); margin:16px;
  font:14px/1.45 system-ui, sans-serif; }
section { background:var(--card); border:1px solid var(--l);
  border-radius:8px; padding:8px 14px; margin:0 0 12px; overflow-x:auto; }
h1 { font-size:20px; margin:0 0 4px; } h2 { font-size:15px; margin:4px 0 8px; }
table { border-collapse:collapse; } td, th { padding:3px 10px;
  border-bottom:1px solid var(--l); text-align:left; }
th { color:var(--m); font-size:12px; text-transform:uppercase; }
.m { color:var(--m); } a { color:var(--a); }
.done { color:var(--done); font-weight:600; }
.running { color:var(--run); font-weight:600; }
pre { font-size:12px; white-space:pre-wrap; margin:0; }
"""


def page(out: str, study: str, dataset: str, running: str,
         steps: list) -> str:
    esc = html.escape
    done = finished_steps(out)
    started = os.path.join(out, "logs", f"{running}.log")
    since = os.path.getmtime(started) if running != "-" and \
        os.path.exists(started) else 0
    rows = []
    for step in steps:
        if step == running:
            state = (f"<span class='running'>running</span> "
                     f"<span class='m'>since {_when(since)}</span>"
                     if since else "<span class='running'>running</span>")
        elif step in done:
            a, b = done[step]
            state = (f"<span class='done'>done</span> "
                     f"<span class='m'>{_duration(b - a)}, {_when(b)}</span>")
        else:
            state = "<span class='m'>to do</span>"
        rows.append(f"<tr><td>{esc(step)}</td><td>{state}</td></tr>")
    tables = "".join(
        f"<tr><td><a href='{esc(p)}'>{esc(p)}</a></td><td>{rows_of(os.path.join(out, p))}</td>"
        f"<td class='m'>{_when(t)}</td></tr>"
        for p, t in files_of(out, (".tsv", ".tsv.gz", ".csv"))
        if not p.endswith(".gz")) or "<tr><td class='m'>none yet</td></tr>"
    reports = "".join(
        f"<li><a href='{esc(p)}'>{esc(p)}</a> <span class='m'>{_when(t)}</span></li>"
        for p, t in files_of(out, (".html",))) or "<li class='m'>none yet</li>"
    tail = log_tail(out, running) if running != "-" else ""
    state = "running" if running != "-" else "between steps or finished"
    return (
        "<!doctype html><html><head><meta charset='utf-8'>"
        "<meta http-equiv='refresh' content='60'>"
        "<meta name='viewport' content='width=device-width'>"
        f"<title>{esc(study)}: live</title><style>{STYLE}</style></head><body>"
        f"<h1>{esc(study)}</h1><div class='m'>dataset {esc(dataset)} · "
        f"{esc(state)} · written {_when(time.time())}, reloads every minute; "
        "the numbers of a run not finished are not final</div>"
        f"<section><h2>Steps</h2><table>{''.join(rows)}</table></section>"
        f"<section><h2>Reports</h2><ul>{reports}</ul></section>"
        f"<section><h2>Result tables</h2><table><tr><th>table</th><th>rows</th>"
        f"<th>written</th></tr>{tables}</table></section>"
        + (f"<section><h2>Log of {esc(running)} (last lines)</h2>"
           f"<pre>{esc(tail)}</pre></section>" if tail else "")
        + "</body></html>\n")


def main(argv: list) -> int:
    """The live page, in the style of the studies' reports (study_page)."""
    from studylib import study_page
    out, study_dir, study, dataset, running, *steps = argv
    study_page.write(out, "live_report.html",
                     study_page.page(out, study_dir, study, dataset, running,
                                     steps, final=False))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
