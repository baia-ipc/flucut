"""The progress page: one row per unit, a summary on top, reloading
itself every minute (no server: a <meta http-equiv="refresh">)."""

import glob
import json
import os
import re
import socket
import subprocess
import time

STYLE = """
:root { --bg:#f6f7f9; --card:#fff; --stripe:#f1f4f8; --fg:#1d1d1f;
  --muted:#6b7280; --line:#e5e7eb; --band:#e8edf5;
  --rerun:#b45309; --reused:#1d4ed8; --done:#15803d; --running:#7c3aed;
  --failed:#b91c1c; --waiting:#6b7280; }
@media (prefers-color-scheme: dark) { :root { --bg:#111317; --card:#181b20;
  --stripe:#1f232a; --fg:#e8e9ed; --muted:#9aa0aa; --line:#2b3038;
  --band:#252b35; --rerun:#f59e0b; --reused:#60a5fa; --done:#4ade80;
  --running:#c4b5fd; --failed:#f87171; --waiting:#9aa0aa; } }
body { background:var(--bg); color:var(--fg); margin:16px;
  font:14px/1.45 system-ui, sans-serif; }
h1 { font-size:22px; margin:0 0 2px; }
.summary { display:flex; flex-wrap:wrap; gap:12px; margin:14px 0 18px; }
.summary > div { background:var(--card); border:1px solid var(--line);
  border-radius:8px; padding:8px 14px; min-width:9em; }
.summary div b { display:block; font-size:22px; }
.muted { color:var(--muted); }
.wrap { overflow-x:auto; background:var(--card); border:1px solid var(--line);
  border-radius:8px; }
table { border-collapse:collapse; width:100%; }
th, td { text-align:left; padding:5px 10px; vertical-align:top; }
th { font-weight:600; font-size:12px; color:var(--muted);
  text-transform:uppercase; position:sticky; top:0; background:var(--card);
  border-bottom:2px solid var(--line); }
td { white-space:nowrap; }
tr.group td { font-weight:700; padding:10px; background:var(--band);
  border-top:1px solid var(--line); }
tbody.unit { border-top:1px solid var(--line); }
tbody.unit.odd td { background:var(--stripe); }
tbody.unit:hover td { background:var(--band); }
tbody.unit td:first-child { border-left:4px solid var(--waiting); }
tbody.unit.s-done td:first-child { border-left-color:var(--done); }
tbody.unit.s-running td:first-child { border-left-color:var(--running); }
tbody.unit.s-failed td:first-child,
tbody.unit.s-interrupted td:first-child { border-left-color:var(--failed); }
td.unit { white-space:normal; min-width:16em; max-width:28em; }
td.unit small, td.build small { display:block; color:var(--muted); }
a.rep { font-size:12px; font-weight:600; margin-left:6px; }
.num { display:inline-block; min-width:2.6em; font-weight:700;
  color:var(--muted); font-variant-numeric:tabular-nums; }
tr.main td { padding-bottom:0; }
tr.detail td { white-space:normal; padding-top:4px; padding-bottom:8px;
  font-size:13px; }
.detail-grid { display:grid; gap:6px 28px;
  grid-template-columns:repeat(auto-fit, minmax(18em, 1fr)); }
.detail-grid h4 { margin:0; font-size:11px; color:var(--muted);
  text-transform:uppercase; font-weight:600; letter-spacing:.03em; }
.badge { display:inline-block; font-weight:600; font-size:11px;
  text-transform:uppercase; padding:1px 7px; border-radius:999px;
  border:1px solid currentColor; }
.rerun { color:var(--rerun); } .reused { color:var(--reused); }
.done { color:var(--done); } .running { color:var(--running); }
.failed, .interrupted { color:var(--failed); }
.waiting, .skipped { color:var(--waiting); }
a { color:var(--reused); }
.hosts { display:flex; flex-wrap:wrap; gap:12px; margin:0 0 16px; }
.host { background:var(--card); border:1px solid var(--line);
  border-radius:8px; padding:8px 14px; min-width:16em; }
.host span { display:block; font-size:13px; }
.host span.node { padding-left:10px; color:var(--muted); }
"""

# the short fields of a unit, one line each; the long ones (outcome,
# reuse, links) go in a full-width line below it
COLUMNS = [("unit", "unit"), ("mode", "mode"), ("machine", "machine"),
           ("state", "state"), ("start", "start"), ("end", "end"),
           ("eta", "rough ETA"), ("hours", "wall h"), ("cpu_hours", "CPU h"),
           ("nice", "nice"),
           ("build", "build / commit")]


def _hours_since(start: str) -> float:
    t = time.mktime(time.strptime(start, "%Y-%m-%d %H:%M:%S"))
    return (time.time() - t) / 3600


def _number(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def saved_hours(row: dict) -> float:
    return sum(_number(a.get("hours_saved")) for a in row.get("reuse") or []
               if a.get("mode") == "reused")


UNITS = {"min": 1 / 60, "h": 1.0, "day": 24.0, "days": 24.0}
QUANTITY = re.compile(r"~?([0-9.]+)\s*(min|h|days?)\b")


def cost_hours(cost: str) -> float:
    """Hours of the plan's cost column: the wall time where it names one
    ("wall ~1.5 days"), else the sum of the times it gives; 1 h if none."""
    wall = re.search(r"wall\s*~?\s*([0-9.]+)\s*(min|h|days?)\b", cost)
    found = [wall.groups()] if wall else QUANTITY.findall(cost)
    hours = sum(float(n) * UNITS[u] for n, u in found)
    return hours or 1.0


def _start_epoch(start: str) -> float:
    return time.mktime(time.strptime(start, "%Y-%m-%d %H:%M:%S"))


def _cpu_counters() -> tuple[int, int]:
    """busy and total jiffies of all processors (/proc/stat)."""
    with open("/proc/stat") as handle:
        f = [int(x) for x in handle.readline().split()[1:]]
    idle = f[3] + (f[4] if len(f) > 4 else 0)
    return sum(f) - idle, sum(f)


def _cpulist(text: str) -> list[int]:
    out = []
    for part in text.strip().split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


def _numa_nodes() -> dict:
    """node -> busy and total jiffies of its processors, and its free
    memory in GB (/proc/stat, /sys/devices/system/node)."""
    per_cpu = {}
    with open("/proc/stat") as handle:
        for line in handle:
            f = line.split()
            if f[0].startswith("cpu") and f[0] != "cpu":
                v = [int(x) for x in f[1:]]
                idle = v[3] + (v[4] if len(v) > 4 else 0)
                per_cpu[int(f[0][3:])] = (sum(v) - idle, sum(v))
    base = "/sys/devices/system/node"
    nodes = {}
    for name in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        if not re.fullmatch(r"node\d+", name):
            continue
        with open(os.path.join(base, name, "cpulist")) as handle:
            cpus = [c for c in _cpulist(handle.read()) if c in per_cpu]
        free = 0.0            # free and reclaimable, as MemAvailable
        with open(os.path.join(base, name, "meminfo")) as handle:
            for line in handle:
                if any(k in line for k in ("MemFree:", "Active(file):",
                                           "Inactive(file):", "SReclaimable:")):
                    free += int(line.split()[-2]) / 2**20
        nodes[name] = {"busy": sum(per_cpu[c][0] for c in cpus),
                       "total": sum(per_cpu[c][1] for c in cpus),
                       "cpus": f"{cpus[0]}-{cpus[-1]}" if cpus else "",
                       "free": round(free)}
    return nodes


def _users() -> str:
    """the users taking more than half a processor now (top)."""
    try:
        out = subprocess.run(["top", "-bn1", "-w", "200"], capture_output=True,
                             text=True, timeout=10).stdout.splitlines()
    except (OSError, subprocess.TimeoutExpired):
        return ""
    use = {}
    for line in out[7:]:
        f = line.split()
        if len(f) > 8:
            try:
                use[f[1]] = use.get(f[1], 0) + float(f[8])
            except ValueError:
                pass
    return ", ".join(f"{u} {v / 100:.0f}" for u, v in
                     sorted(use.items(), key=lambda x: -x[1]) if v > 50)


def host_status(folder: str) -> list[dict]:
    """Write this host's status to <folder>/<host>.json (the processors'
    load and use since the last render, memory, /dev/shm, the users
    taking the processors), and return those of all hosts."""
    os.makedirs(folder, exist_ok=True)
    host = socket.gethostname().split(".")[0]
    path = os.path.join(folder, f"{host}.json")
    try:
        with open(path) as handle:
            prev = json.load(handle)
    except (OSError, ValueError):
        prev = {}
    busy, total = _cpu_counters()
    d_busy, d_total = busy - prev.get("busy", 0), total - prev.get("total", 0)
    info = {}
    with open("/proc/meminfo") as handle:
        for line in handle:
            k, v = line.split(":", 1)
            info[k] = int(v.split()[0]) / 2**20
    shm = os.statvfs("/dev/shm")
    status = {
        "host": host, "time": time.time(), "busy": busy, "total": total,
        "use": round(100 * d_busy / d_total) if prev and d_total > 0 else None,
        "load": [round(x, 1) for x in os.getloadavg()],
        "cpus": os.cpu_count(), "mem_free": round(info["MemAvailable"]),
        "mem_total": round(info["MemTotal"]),
        "shm_used": round((shm.f_blocks - shm.f_bfree) * shm.f_frsize / 2**30),
        "users": _users(), "nodes": {}}
    for name, n in _numa_nodes().items():
        p = prev.get("nodes", {}).get(name, {})
        db, dt = n["busy"] - p.get("busy", 0), n["total"] - p.get("total", 0)
        n["use"] = round(100 * db / dt) if p and dt > 0 else None
        status["nodes"][name] = n
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as handle:
        json.dump(status, handle)
    os.replace(tmp, path)
    hosts = []
    for name in sorted(os.listdir(folder)):
        if name.endswith(".json"):
            try:
                with open(os.path.join(folder, name)) as handle:
                    hosts.append(json.load(handle))
            except (OSError, ValueError):
                pass
    return hosts


def node_lines(h: dict, esc) -> str:
    return "".join(
        f"<span class='node'>{esc(k)} ({esc(n['cpus'])}): "
        f"{'' if n.get('use') is None else str(n['use']) + '% busy · '}"
        f"{n['free']} GB free</span>"
        for k, n in sorted((h.get("nodes") or {}).items()))


def hosts_html(hosts: list[dict], esc) -> str:
    cards = []
    for h in hosts:
        old = time.time() - h["time"] > 300
        use = "" if h.get("use") is None else f" · {h['use']}% busy"
        cards.append(
            f"<div class='host'><b>{esc(h['host'])}</b>"
            f"{' <span class=failed>stale</span>' if old else ''}"
            f"<span>load {h['load'][0]:g} / {h['cpus']} processors{use}</span>"
            f"<span>memory {h['mem_free']} of {h['mem_total']} GB free · "
            f"/dev/shm {h['shm_used']} GB</span>"

            f"{node_lines(h, esc)}"
            f"<span class='muted'>"
            f"{esc(h.get('users') or 'no user above half a processor')}"
            f"</span></div>")
    return f"<div class='hosts'>{''.join(cards)}</div>" if cards else ""


REPORT_ROOTS = os.environ.get(
    "RUN_PROGRESS_REPORT_ROOTS", "../results ../processed").split()
SKIP = re.compile(r"/(work|irma|logs|intermediate|figures|tables|scripts|"
                  r"locks|previous_results|run_info|\.snakemake)(/|$)")


def _html_files(folder: str, depth: int = 4) -> list[str]:
    """The HTML files of an output folder, not inside its work, IRMA or
    previous results (paths relative to the folder)."""
    out = []
    base = folder.rstrip("/")
    for here, dirs, files in os.walk(base, followlinks=False):
        rel = here[len(base):]
        if rel.count("/") >= depth or SKIP.search(rel + "/"):
            dirs[:] = []
            continue
        dirs[:] = sorted(d for d in dirs if not SKIP.search(f"/{d}/"))
        out += [os.path.join(rel, f).lstrip("/") for f in sorted(files)
                if f.endswith(".html")]
    return out


def _report_list(base: str, files: list[str], here: str, mark: str) -> str:
    """The reports of a folder, the shallowest (summaries) first; a report
    repeated per sample (the same name in many folders) on one line."""
    by_name = {}
    for f in files:
        by_name.setdefault(re.sub(r"^.*?/(?=[^/]+/[^/]+$)", "", f)
                           if f.count("/") >= 2 else f, []).append(f)
    lines = []
    for name, group in sorted(by_name.items(),
                              key=lambda x: (min(g.count("/") for g in x[1]),
                                             x[0])):
        if len(group) > 5:
            each = "".join(
                f"<li><a href='"
                f"{os.path.relpath(os.path.join(base, g), here)}'>"
                f"{os.path.dirname(os.path.dirname(g)) or g}</a></li>"
                for g in group)
            lines.append(f"<li><details><summary>{len(group)} × {name} "
                         f"<span class='m'>(one per sample)</span>"
                         f"{mark}</summary>"
                         f"<ul class='each'>{each}</ul></details></li>")
        else:
            lines += [f"<li><a href='"
                      f"{os.path.relpath(os.path.join(base, g), here)}'>"
                      f"{g}</a>{mark}</li>"
                      for g in group]
    return "".join(lines)


def _fold_long(items: str, what: str, keep: int = 5) -> str:
    """A list of more than <keep> entries folded under its count."""
    n = items.count("<li")
    if n <= keep:
        return items
    return (f"<li><details><summary>{n} {what}</summary><ul>{items}</ul>"
            "</details></li>")


def section_reports(folder: str) -> str:
    """The reports of the paper's sections (code/studies/sections/*.yaml),
    made again into <folder>/sections/; their list, linked."""
    code = os.path.abspath("../code")
    specs = sorted(glob.glob(
        os.path.join(code, "studies", "sections", "*.yaml")))
    if not specs:
        return ""
    python = os.path.abspath("../.conda/studies/bin/python")
    env = dict(os.environ, PYTHONPATH=os.path.join(code, "studies", "lib"))
    items = []
    for spec in specs:
        name = os.path.basename(spec)[:-5]
        out = os.path.join(folder, "sections", f"{name}.html")
        try:
            subprocess.run([python, "-m", "studylib.section_report", spec,
                            os.path.dirname(code), out], env=env,
                           capture_output=True, timeout=300)
        except (OSError, subprocess.TimeoutExpired):
            pass
        title = name
        try:
            with open(spec) as handle:
                for line in handle:
                    if line.startswith("title:"):
                        title = line.split(":", 1)[1].strip()
                        break
        except OSError:
            pass
        if os.path.exists(out):
            items.append(f"<li><a href='sections/{name}.html'>"
                         f"{html_escape(title)}</a></li>")
    return ("<section><h2>Sections of the paper</h2><p class='m'>the most "
            "important results of the studies, by Results section</p>"
            f"<ol>{''.join(items)}</ol></section>") if items else ""


def html_escape(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _summaries(folder: str) -> str:
    """The pages kept in the reports folder itself (an index of reports,
    a preview of a study's report): listed first."""
    items = []
    for name in sorted(os.listdir(folder)):
        path = os.path.join(folder, name)
        if name.endswith(".html") and name != "index.html":
            items.append(f"<li><a href='{name}'>{name}</a></li>")
        elif os.path.isdir(path) and not os.path.islink(path):
            for f in _html_files(path):
                if "/" in f or os.path.isdir(os.path.join(path, "results")):
                    items.append(f"<li><a href='{name}/{f}'>"
                                 f"{name}/{f}</a></li>")
    return "".join(items)


def make_study_report(out: str, row: dict) -> None:
    """study_report.html of a finished unit's output folder that has none
    (a benchmark or a check as well as a study): the README of its code
    (the evaluation named in run_info, else the plan's study column), its
    tables and figures (studylib.study_report of the repository)."""
    code = os.path.abspath("../code")
    name, dataset = row.get("unit", ""), os.path.basename(out)
    info = os.path.join(out, "run_info", "run.tsv")
    study_dir = ""
    if os.path.exists(info):
        with open(info) as handle:
            items = dict(l.rstrip("\n").split("\t", 1)
                         for l in handle if "\t" in l)
        name = items.get("evaluation", name)
        dataset = items.get("dataset_name", dataset)
        for kind in ("studies", "benchmark"):
            if os.path.isdir(os.path.join(code, kind, name)):
                study_dir = os.path.join(code, kind, name)
    if not study_dir:
        guess = os.path.join(code, row.get("study", "").split(" ")[0])
        study_dir = guess if os.path.isdir(guess) else out
    python = os.path.abspath("../.conda/studies/bin/python")
    env = dict(os.environ, PYTHONPATH=os.path.join(code, "studies", "lib"))
    subprocess.run([python, "-m", "studylib.study_report", out, study_dir,
                    name, dataset], env=env, capture_output=True, timeout=300)


def report_index(rows: list[dict], folder: str, every: float = 600) -> None:
    """<folder>/index.html and a link per output folder in
    <folder>/<unit>/: the output folders are found by the mark move_aside
    leaves in their previous_results/ (its first line names the unit), so
    every study's reports are here from its start, without listing them
    anywhere. Made again at most every <every> seconds."""
    index = os.path.join(folder, "index.html")
    if os.path.exists(index) and time.time() - os.path.getmtime(index) < every:
        return
    states = {r["unit"]: r for r in rows}
    found = {}
    for root in REPORT_ROOTS:
        for here, dirs, files in os.walk(root):
            if here[len(root):].count("/") >= 4:
                dirs[:] = []
                continue
            if "previous_results" in dirs:
                mark = os.path.join(here, "previous_results", ".moved_aside_by")
                if os.path.exists(mark):
                    with open(mark) as handle:
                        unit = handle.readline().strip()
                    found.setdefault(unit, []).append(os.path.abspath(here))
            dirs[:] = [d for d in dirs if d not in ("previous_results", "work",
                                                    "irma", "logs", "reads")]
    os.makedirs(folder, exist_ok=True)
    here = os.path.abspath(folder)
    tmp_map = os.path.join(folder, f"outputs.json.{os.getpid()}")
    with open(tmp_map, "w") as handle:      # for the page's report links
        json.dump(found, handle)
    os.replace(tmp_map, os.path.join(folder, "outputs.json"))
    parts = []
    for unit in sorted(found, key=lambda u: float(
            states.get(u, {}).get("order") or 0)):
        r = states.get(unit, {})
        state = r.get("state", "?")
        os.makedirs(os.path.join(folder, unit), exist_ok=True)
        items = []
        for out in sorted(found[unit]):
            if (state == "done" and "/datasets/" not in out + "/"
                    and not os.path.exists(
                        os.path.join(out, "study_report.html"))):
                try:                       # every finished unit has one
                    make_study_report(out, r)
                except (OSError, subprocess.TimeoutExpired):
                    pass
            name = os.path.relpath(out, os.path.dirname(here.rstrip("/"))
                                   + "/../..").replace("/", "__")
            link = os.path.join(folder, unit, name)
            if os.path.lexists(link) and os.readlink(link) != out:
                os.remove(link)
            if not os.path.lexists(link):
                os.symlink(out, link)
            mark = "" if state == "done" else \
                f" <span class='badge'>{state}, not final</span>"
            li = _report_list(out, _html_files(out), here, mark) or \
                "<li class='m'>no HTML report yet</li>"
            prev = os.path.join(out, "previous_results")
            lo = _report_list(prev, _html_files(prev), here, "") or \
                "<li class='m'>none</li>"
            li = _fold_long(li, "reports")
            lo = _fold_long(lo, "previous reports")
            main = next((f for f in ("study_report.html", "live_report.html")
                         if os.path.exists(os.path.join(out, f))), "")
            lead_text = ('report of the study' if main == 'study_report.html'
                         else 'live report')
            lead_mark = mark if main != 'study_report.html' else ''
            lead = (f"<a class='lead' href='"
                    f"{os.path.relpath(os.path.join(out, main), here)}'>"
                    f"{lead_text}"
                    f"</a>{lead_mark}") if main else \
                "<span class='m'>no study report yet</span>"
            name_out = os.path.relpath(out, os.path.dirname(here) + '/../..')
            parts_out = name_out.split("/")
            heading = (" · ".join(parts_out[1:])
                       if parts_out[0] == "results" and len(parts_out) > 1
                       else name_out)
            rel_results = os.path.relpath(os.path.join(out, 'results'), here)
            rel_previous = os.path.relpath(
                os.path.join(out, 'previous_results'), here)
            items.append(f"<div class='out'><h3>{heading}</h3><div>{lead}</div>"
                         f"<div class='cols'><div><h4>reports of this rerun"
                         f"</h4><ul>{li}</ul></div>"
                         f"<div><h4>previous reports</h4><ul>{lo}</ul></div>"
                         f"</div>"
                         f"<div class='m small'>results: "
                         f"<a href='{os.path.relpath(out, here)}'>folder</a>"
                         f" · <a href='"
                         f"{rel_results}"
                         f"'>results/</a>"
                         f" · <a href='"
                         f"{rel_previous}"
                         f"'>previous_results/</a>"
                         f"</div></div>")
        parts.append(f"<section id='{unit}'><h2><span class='num'>"
                     f"{r.get('order', '')}</span> {unit}"
                     f" <span class='st {state}'>{state}</span></h2>"
                     f"{''.join(items)}</section>")
    page = ("<!doctype html><html><head><meta charset='utf-8'>"
            "<meta http-equiv='refresh' content='300'>"
            "<title>Rerun reports</title><style>"
            ":root{--bg:#f6f7f9;--card:#fff;--fg:#1d1d1f;--m:#6b7280;"
            "--l:#e5e7eb;--a:#1d4ed8}"
            "@media (prefers-color-scheme:dark){:root{--bg:#111317;"
            "--card:#181b20;--fg:#e8e9ed;--m:#9aa0aa;--l:#2b3038;"
            "--a:#60a5fa}}"
            "body{background:var(--bg);color:var(--fg);"
            "font:14px/1.45 system-ui,sans-serif;margin:16px}"
            "section{background:var(--card);border:1px solid var(--l);"
            "border-radius:8px;padding:8px 14px;margin:0 0 12px}"
            "h2{font-size:16px;margin:4px 0}"
            ".num{color:var(--m);display:inline-block;min-width:2.6em}"
            ".st{font-size:11px;text-transform:uppercase;color:var(--m)}"
            ".st.done{color:#15803d}.st.running{color:#7c3aed}"
            ".st.failed{color:#b91c1c}"
            ".cols{display:grid;grid-template-columns:1fr 1fr;gap:16px}"
            "h4{margin:4px 0;font-size:11px;color:var(--m);"
            "text-transform:uppercase}ul{margin:0;padding-left:18px}"
            ".m{color:var(--m)}.badge{font-size:11px;color:#7c3aed}"
            "a{color:var(--a)}.out{margin:6px 0}"
            "summary{cursor:pointer}ul.each{columns:2 22em;font-size:13px}"
            "a.lead{font-weight:700;font-size:15px}"
            ".small{font-size:12px;margin-top:4px}"
            ".out{border:1px solid var(--l);border-radius:8px;"
            "padding:8px 12px;margin:10px 0;"
            "background:var(--bg)}.out h3{margin:0 0 4px;font-size:14px}"
            "</style></head><body><h1>Reports of the rerun</h1>"
            f"<p class='m'>Every output folder of a unit, found by its "
            f"previous_results/ mark; "
            f"links to its folder in this directory ({unit_count(found)} "
            f"units). Made {time.strftime('%Y-%m-%d %H:%M')}, "
            "again every 10 minutes. "
            "Reports of a unit not done are not final.</p>"
            + section_reports(folder)
            + (f"<section><h2>Summary reports</h2>"
               f"<ul>{_summaries(folder)}</ul></section>"
               if _summaries(folder) else "")
            + "".join(parts) + "</body></html>")
    tmp = f"{index}.{os.getpid()}.tmp"
    with open(tmp, "w") as handle:
        handle.write(page)
    os.replace(tmp, index)


def unit_count(found: dict) -> int:
    return len(found)


def probe(unit: str) -> str:
    """"done total" printed by units/<unit>.progress.sh (the units folder
    of the drivers' working folder, or RUN_PROGRESS_UNITS), a probe
    counting the unit's finished outputs; "" without one."""
    script = os.path.join(os.environ.get("RUN_PROGRESS_UNITS", "units"),
                          f"{unit}.progress.sh")
    if not os.path.exists(script):
        return ""
    try:
        out = subprocess.run(["bash", script], capture_output=True,
                             text=True, timeout=20).stdout.split()
        done, total = float(out[0]), float(out[1])
        return f"{done:g} {total:g}" if total > 0 else ""
    except (OSError, ValueError, IndexError, subprocess.TimeoutExpired):
        return ""


def running_end(r: dict, now: float) -> float:
    """A running unit's rough end: from its measured progress where a
    probe gives it (start + elapsed / fraction done), else the plan's
    cost, or, past that, a quarter of its elapsed time more."""
    start = _start_epoch(r["start"])
    elapsed = now - start
    try:
        done, total = (float(x) for x in r.get("progress", "").split())
    except ValueError:
        done = total = 0
    if total and 0 < done < total and elapsed > 300:
        return start + elapsed * total / done
    if total and done >= total:
        return now + 300
    planned = start + cost_hours(r.get("cost", "")) * 3600
    return planned if planned > now + 600 else now + max(600, elapsed / 4)


def projected_ends(rows: list[dict], drivers=()) -> dict:
    """Rough end time (epoch) of every unit not finished: the plan's cost
    from the start of a running unit; a waiting one queued on its hosts
    (each with the slots of its driver) in plan order, after its
    dependencies. A finished unit's end is its end."""
    now = time.time()
    slots = {d["host"]: int(d.get("slots", 1)) for d in drivers}
    lanes, ends = {}, {}
    names = {r["unit"] for r in rows}
    for r in rows:
        if r["state"] in ("done", "skipped") and r.get("end"):
            ends[r["unit"]] = _start_epoch(r["end"])
    for r in rows:                       # running units hold their lanes
        if r["state"] == "running" and r.get("start"):
            end = running_end(r, now)
            ends[r["unit"]] = end
            lanes.setdefault(r.get("host", ""), []).append(end)
    for r in rows:
        if r["unit"] in ends or r["state"] in ("done", "skipped"):
            continue
        needs = [d.strip() for d in r.get("depends", "").replace(";", ",")
                 .split(",") if d.strip() in names]
        ready = max([now] + [ends.get(d, now) for d in needs])
        best = None
        for host in [m.strip() for m in r.get("machine", "").split(",")
                     if m.strip()]:
            lane = lanes.setdefault(host, [])
            free = sorted(lane)[0] if len(lane) >= slots.get(host, 1) else now
            start = max(ready, free)
            if best is None or start < best[0]:
                best = (start, host)
        start, host = best or (ready, "")
        end = start + cost_hours(r.get("cost", "")) * 3600
        lane = lanes.setdefault(host, [])
        if len(lane) >= slots.get(host, 1):
            lane.remove(sorted(lane)[0])
        lane.append(end)
        ends[r["unit"]] = end
    return ends


def _when(epoch: float) -> str:
    return time.strftime("%a %d %H:%M", time.localtime(epoch))


def summary(rows: list[dict]) -> dict:
    starts = [r["start"] for r in rows if r.get("start")]
    ended = [r for r in rows if r.get("end") and r.get("hours")]
    finished = [r for r in rows if r["state"] in ("done", "skipped")]
    return {
        "done": len(finished), "total": len(rows),
        "failed": sum(r["state"] in ("failed", "interrupted") for r in rows),
        "running": [r for r in rows if r["state"] == "running"],
        "elapsed": _hours_since(min(starts)) if starts else 0.0,
        "saved": sum(saved_hours(r) for r in rows),
        # what the finished units cost, and what they would have cost
        # with every reused arm repeated
        "spent": sum(_number(r.get("hours")) for r in ended),
    }


def reuse_cell(row: dict, esc) -> str:
    arms = row.get("reuse") or []
    if not arms:
        return ""
    parts = []
    for a in arms:
        mode = a.get("mode", "")
        text = f"<span class='badge {esc(mode)}'>{esc(mode)}</span> " \
               f"{esc(a.get('arm', ''))}"
        if mode == "reused" and a.get("hours_saved"):
            text += (f" <span class='muted'>(saves "
                     f"{esc(a['hours_saved'])} h)</span>")
        if a.get("checked_against"):
            text += (f"<br><span class='muted'>"
                     f"{esc(a['checked_against'])}</span>")
        parts.append(text)
    saved = saved_hours(row)
    total = f"<b>{saved:.1f} h saved</b><br>" if saved else ""
    return total + "<br>".join(parts)


def report_link(row: dict, outputs: dict, esc) -> str:
    """The unit's report: its study report (or live report) where it has
    one output, its section of the reports index where it has several."""
    outs = outputs.get(row["unit"], [])
    if len(outs) > 1:
        return (f" <a class='rep' href='reports/index.html#"
                f"{esc(row['unit'])}'>reports</a>")
    for out in outs:
        for name, label in (("study_report.html", "report"),
                            ("live_report.html", "live report")):
            path = os.path.join(out, name)
            if os.path.exists(path):
                rel = os.path.relpath(path, os.path.abspath("state"))
                return f" <a class='rep' href='{esc(rel)}'>{label}</a>"
    return ""


def links_cell(row: dict, esc) -> str:
    """Links to a unit's reports and tables as soon as they exist, each
    marked with the unit's state until it is done; a file not written
    yet is named, not linked."""
    links = row.get("links") or []
    if not links:
        return "<span class='muted'>no report or table</span>" \
            if row.get("state") == "done" else ""
    state = row.get("state", "")
    parts = []
    for l in links:
        label = esc(l.get("label") or l["path"])
        if not l.get("exists"):
            when = "written when the unit ends" if l.get("written") == "end" \
                else "not written yet"
            parts.append(f"{label} <span class='muted'>({when})</span>")
            continue
        mark = "" if state == "done" or "previous" in l.get("label", "") \
            else (f" <span class='badge {esc(state)}'>{esc(state)}, "
                  f"not final</span>")
        parts.append(f"<a href='{esc(l['path'])}'>{label}{mark}</a>")
    if len(parts) > 6:          # a long list folded under its count
        return (f"<details><summary>{len(parts)} results</summary>"
                + "<br>".join(parts) + "</details>")
    return "<br>".join(parts)


def driver_text(d: dict, esc) -> str:
    if time.time() - d["heartbeat"] >= 300:
        return f"{esc(d['host'])}: <b class=failed>DEAD</b>"
    units = d.get("units", [d["unit"]] if d.get("unit") else [])
    text = f"{esc(d['host'])}: {len(units)} of {d.get('slots', 1)} units"
    if d.get("waiting"):
        text += f" <span class='muted'>(holding: {esc(d['waiting'])})</span>"
    return text


def page(rows: list[dict], rendered: str, esc, drivers=()) -> str:
    try:
        with open(os.path.join("state", "reports", "outputs.json")) as handle:
            outputs = json.load(handle)
    except (OSError, ValueError):
        outputs = {}
    for r in rows:
        if r["state"] == "running":
            r["progress"] = probe(r["unit"])
            paused = os.path.join(
                os.environ.get("RUN_PROGRESS_PAUSED",
                               os.path.join("state", "paused")), r["unit"])
            if os.path.exists(paused):          # frozen by hand (SIGSTOP)
                with open(paused) as handle:
                    r["paused"] = handle.read().strip()
    try:                         # every study's reports, from its start
        if os.environ.get("RUN_PROGRESS_HOSTS") != "off":
            report_index(rows, os.path.join("state", "reports"))
    except OSError:
        pass
    folder = os.environ.get("RUN_PROGRESS_HOSTS",
                            os.path.join("state", "hosts"))
    try:                         # (RUN_PROGRESS_HOSTS=off: no host status)
        hosts = host_status(folder) if folder != "off" else []
    except OSError:
        hosts = []
    s = summary(rows)
    ends = projected_ends(rows, drivers)
    for r in rows:
        if r["state"] not in ("done", "skipped") and r["unit"] in ends:
            r["eta"] = "~" + _when(ends[r["unit"]])
    finish = max(ends.values()) if ends else 0
    alive = [driver_text(d, esc) for d in drivers]
    running = ", ".join(f"{esc(r['unit'])} ({esc(r.get('host', ''))}, since "
                        f"{esc(r['start'][11:16])})" for r in s["running"])
    out = ["<!doctype html><html><head><meta charset='utf-8'>",
           "<meta http-equiv='refresh' content='60'>",
           "<meta name='viewport' content='width=device-width'>",
           "<title>Rerun progress</title>", f"<style>{STYLE}</style>",
           "</head><body><h1>Rerun progress</h1>",
           f"<div class='muted'>rendered {esc(rendered)}; reloads every "
           f"minute</div><div class='summary'>",
           f"<div><b>{s['done']} / {s['total']}</b>units done</div>",
           f"<div><b>{s['failed']}</b>failed or interrupted</div>",
           f"<div><b>~{_when(finish) if finish else '-'}</b>rough end of "
           f"everything (measured progress, else plan costs)</div>",
           f"<div><b>{s['elapsed']:.1f} h</b>since the first start</div>",
           f"<div><b>{s['saved']:.1f} h</b>saved by reuse, of "
           f"{s['spent'] + s['saved']:.1f} h the finished units would have "
           f"cost without it</div>",
           f"<div><b>{len(s['running'])}</b>running: "
           f"{running or 'nothing'}</div>",
           f"<div><b>{len(drivers)}</b>drivers: "
           f"{', '.join(alive) or 'none'}</div>"
           f"<div><b><a href='reports/index.html'>reports</a></b>"
           f"every study's reports, "
           f"and the <a href='reports/index.html'>sections of the paper</a>"
           f"</div></div>",
           hosts_html(hosts, esc),
           "<div class='wrap'><table><tr>"]
    out += [f"<th>{esc(title)}</th>" for _, title in COLUMNS]
    out.append("</tr>")
    group, n_unit = None, 0
    for r in rows:
        if r.get("group") != group:
            group = r.get("group")
            out.append(f"<tbody><tr class='group'><td colspan='{len(COLUMNS)}'>"
                       f"{esc(group or '')}</td></tr></tbody>")
        n_unit += 1
        cells = []
        for key, _ in COLUMNS:
            value = esc(str(r.get(key, "")))
            if key == "unit":
                sub = " · ".join(esc(str(r.get(k, ""))) for k in
                                 ("study", "arm") if r.get(k))
                num = esc(str(r.get("order", "")))
                cells.append(f"<td class='unit'><span class='num'>{num}"
                             f"</span> <b>{value}</b>"
                             f"{report_link(r, outputs, esc)}"
                             f"<small>{sub}</small></td>")
                continue
            if key == "build":
                cells.append(f"<td class='build'>{value}<small>"
                             f"{esc(str(r.get('commit', '')))}</small></td>")
                continue
            if key in ("start", "end"):
                value = esc(str(r.get(key, ""))[5:16])
            if key == "machine" and r.get("host") and \
                    r.get("host") != r.get("machine"):
                value += f" <span class='muted'>({esc(r['host'])})</span>"
            if key in ("mode", "state"):
                value = f"<span class='badge {value}'>{value}</span>"
            if key == "state" and r["state"] == "running" and r.get("start"):
                value += (f" <span class='muted'>"
                          f"{_hours_since(r['start']):.1f} h</span>")
                if r.get("paused"):
                    value += (" <span class='badge failed' title='"
                              f"{esc(r['paused'])}'>paused</span>")
                if r.get("progress"):
                    d, t = r["progress"].split()
                    value += f" <span class='muted'>{d} of {t}</span>"
            cells.append(f"<td>{value}</td>")
        out.append(f"<tbody class='unit {'odd' if n_unit % 2 else 'even'} "
                   f"s-{esc(r.get('state', ''))}'>"
                   "<tr class='main'>" + "".join(cells) + "</tr>")
        parts = []
        for title, body in (("what came of it", esc(str(r.get("outcome", "")))),
                            ("expected", esc(str(r.get("expected", "")))),
                            ("IRMA arms reused / rerun", reuse_cell(r, esc)),
                            ("results", links_cell(r, esc))):
            if body:
                parts.append(f"<div><h4>{title}</h4>{body}</div>")
        out.append(f"<tr class='detail'><td colspan='{len(COLUMNS)}'>"
                   f"<div class='detail-grid'>{''.join(parts)}</div></td></tr>"
                   "</tbody>")
    out.append("</table></div></body></html>\n")
    return "\n".join(out)
