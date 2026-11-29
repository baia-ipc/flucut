"""The progress page: one row per unit, a summary on top, reloading
itself every minute (no server: a <meta http-equiv="refresh">)."""

import time

STYLE = """
:root { --bg:#fff; --fg:#1d1d1f; --muted:#6e6e73; --line:#e3e3e8;
  --rerun:#b45309; --reused:#1d4ed8; --done:#15803d; --running:#7c3aed;
  --failed:#b91c1c; --waiting:#6e6e73; }
@media (prefers-color-scheme: dark) { :root { --bg:#16161a; --fg:#ececf1;
  --muted:#9a9aa3; --line:#2c2c33; --rerun:#f59e0b; --reused:#60a5fa;
  --done:#4ade80; --running:#c4b5fd; --failed:#f87171; --waiting:#9a9aa3; } }
body { background:var(--bg); color:var(--fg); margin:16px;
  font:14px/1.4 system-ui, sans-serif; }
h1 { font-size:20px; margin:0 0 4px; }
.summary { display:flex; flex-wrap:wrap; gap:24px; margin:12px 0 16px; }
.summary div b { display:block; font-size:22px; }
.muted { color:var(--muted); }
table { border-collapse:collapse; width:100%; }
th, td { text-align:left; padding:4px 8px; border-bottom:1px solid var(--line);
  vertical-align:top; }
th { font-weight:600; color:var(--muted); position:sticky; top:0;
  background:var(--bg); }
tr.group td { font-weight:600; padding-top:14px; }
.badge { font-weight:600; font-size:12px; text-transform:uppercase; }
.rerun { color:var(--rerun); } .reused { color:var(--reused); }
.done { color:var(--done); } .running { color:var(--running); }
.failed, .interrupted { color:var(--failed); }
.waiting, .skipped { color:var(--waiting); }
.wrap { overflow-x:auto; }
td { white-space:nowrap; }
td.unit { white-space:normal; min-width:16em; max-width:28em; }
td.unit small, td.build small { display:block; color:var(--muted); }
tr.main td { border-bottom:none; padding-bottom:0; }
tr.detail td { white-space:normal; padding-top:2px; font-size:13px; }
.detail-grid { display:grid; gap:4px 24px;
  grid-template-columns:repeat(auto-fit, minmax(18em, 1fr)); }
.detail-grid h4 { margin:0; font-size:11px; color:var(--muted);
  text-transform:uppercase; font-weight:600; }
"""

# the short fields of a unit, one line each; the long ones (outcome,
# reuse, links) go in a full-width line below it
COLUMNS = [("unit", "unit"), ("mode", "mode"), ("machine", "machine"),
           ("state", "state"), ("start", "start"), ("end", "end"),
           ("hours", "wall h"), ("cpu_hours", "CPU h"), ("nice", "nice"),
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
    s = summary(rows)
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
    group = None
    for r in rows:
        if r.get("group") != group:
            group = r.get("group")
            out.append(f"<tr class='group'><td colspan='{len(COLUMNS)}'>"
                       f"{esc(group or '')}</td></tr>")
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
            cells.append(f"<td>{value}</td>")
        out.append("<tr class='main'>" + "".join(cells) + "</tr>")
        parts = []
        for title, body in (("what came of it", esc(str(r.get("outcome", "")))),
                            ("expected", esc(str(r.get("expected", "")))),
                            ("IRMA arms reused / rerun", reuse_cell(r, esc)),
                            ("results", links_cell(r, esc))):
            if body:
                parts.append(f"<div><h4>{title}</h4>{body}</div>")
        out.append(f"<tr class='detail'><td colspan='{len(COLUMNS)}'>"
                   f"<div class='detail-grid'>{''.join(parts)}</div></td></tr>")
    out.append("</table></div></body></html>\n")
    return "\n".join(out)
