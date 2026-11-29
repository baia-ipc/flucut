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
"""

COLUMNS = [("unit", "unit"), ("study", "study"), ("arm", "arm"),
           ("mode", "reused / rerun"), ("machine", "machine"),
           ("state", "state"), ("start", "start"), ("end", "end"),
           ("hours", "hours"), ("build", "build"), ("commit", "commit"),
           ("outcome", "what came of it")]


def _hours_since(start: str) -> float:
    t = time.mktime(time.strptime(start, "%Y-%m-%d %H:%M:%S"))
    return (time.time() - t) / 3600


def summary(rows: list[dict]) -> dict:
    starts = [r["start"] for r in rows if r.get("start")]
    finished = [r for r in rows if r["state"] in ("done", "skipped")]
    return {
        "done": len(finished), "total": len(rows),
        "failed": sum(r["state"] in ("failed", "interrupted") for r in rows),
        "running": [r for r in rows if r["state"] == "running"],
        "elapsed": _hours_since(min(starts)) if starts else 0.0,
    }


def page(rows: list[dict], rendered: str, esc, drivers=()) -> str:
    s = summary(rows)
    alive = [f"{esc(d['host'])}: {'alive' if time.time() - d['heartbeat'] < 300 else '<b class=failed>DEAD</b>'}"
             for d in drivers]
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
            if key in ("mode", "state"):
                value = f"<span class='badge {value}'>{value}</span>"
            if key == "state" and r["state"] == "running" and r.get("start"):
                value += (f" <span class='muted'>"
                          f"{_hours_since(r['start']):.1f} h</span>")
            cells.append(f"<td>{value}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    out.append("</table></div></body></html>\n")
    return "\n".join(out)
