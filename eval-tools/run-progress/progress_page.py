"""The progress page: one row per unit, a summary on top, reloading
itself every minute (no server: a <meta http-equiv="refresh">)."""

import os
import re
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
"""

# the short fields of a unit, one line each; the long ones (outcome,
# reuse, links) go in a full-width line below it
COLUMNS = [("unit", "unit"), ("mode", "mode"), ("machine", "machine"),
           ("state", "state"), ("start", "start"), ("end", "end"),
           ("eta", "rough ETA"), ("hours", "wall h"), ("cpu_hours", "CPU h"), ("nice", "nice"),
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
        for host in [m.strip() for m in r.get("machine", "").split(",") if m.strip()]:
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
            text += f" <span class='muted'>(saves {esc(a['hours_saved'])} h)</span>"
        if a.get("checked_against"):
            text += f"<br><span class='muted'>{esc(a['checked_against'])}</span>"
        parts.append(text)
    saved = saved_hours(row)
    total = f"<b>{saved:.1f} h saved</b><br>" if saved else ""
    return total + "<br>".join(parts)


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
            else f" <span class='badge {esc(state)}'>{esc(state)}, not final</span>"
        parts.append(f"<a href='{esc(l['path'])}'>{label}{mark}</a>")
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
    for r in rows:
        if r["state"] == "running":
            r["progress"] = probe(r["unit"])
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
           f"<div><b>{len(drivers)}</b>drivers: {', '.join(alive) or 'none'}</div></div>",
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
                cells.append(f"<td class='unit'><b>{value}</b>"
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
