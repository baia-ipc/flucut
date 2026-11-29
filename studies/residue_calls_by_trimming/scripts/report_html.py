"""HTML pieces of the report: one self-contained page (figures
embedded, no external files), readable in light and dark themes."""

import base64
import html

import pandas as pd

CSS = """
:root { --bg:#fcfcfb; --card:#f3f2ee; --ink:#0b0b0b; --ink2:#52514e;
  --grid:#e4e3df; --primary:#0a72f5; --accent:#f84a2a; --brand:#03215a;
  --ok:#0ca30c; --warn:#c98500; --bad:#d03b3b; --okbg:#e3f4e3;
  --warnbg:#fdf0d0; --badbg:#f9e1e1; --nabg:#ecebe7; }
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) { --bg:#1a1a19; --card:#24241f;
    --ink:#f0efec; --ink2:#c3c2b7; --grid:#3a3936; --primary:#4d9bff;
    --accent:#ff6b4f; --brand:#9cc2ff; --warn:#fab219; --bad:#e66767;
    --okbg:#17361a; --warnbg:#3d3115; --badbg:#432020; --nabg:#33322f; }
  :root:not([data-theme="light"]) figure img { background:#fcfcfb; }
}
body { background:var(--bg); color:var(--ink); margin:0;
  font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif; }
main { max-width:1280px; margin:0 auto; padding:20px 16px 56px; }
h1 { font-size:1.5em; margin:0 0 2px; color:var(--brand); }
h2 { font-size:1.15em; margin:0; display:inline; color:var(--brand); }
details.sec { border-top:2px solid var(--accent); margin-top:22px;
  padding-top:6px; }
details.sec > summary { cursor:pointer; font-size:1em; margin:0 0 8px;
  color:inherit; list-style:none; display:block; user-select:none; }
details.sec > summary::-webkit-details-marker { display:none; }
details.sec > summary::before { content:"\\25b8"; color:var(--accent);
  display:inline-block; width:1.1em; }
details.sec[open] > summary::before { content:"\\25be"; }
details.sec > summary:hover h2 { text-decoration:underline; }
h3 { font-size:1em; margin:0 0 6px; color:var(--brand); }
a { color:var(--primary); }
.sub { color:var(--ink2); margin:0 0 8px; font-size:.9em; }
.toc { font-size:.9em; margin:6px 0 0; }
.tiles { display:flex; flex-wrap:wrap; gap:10px; margin:10px 0; }
.tile { background:var(--card); border-radius:10px; padding:8px 14px;
  min-width:140px; flex:1 1 140px; }
.tile b { display:block; font-size:1.5em; }
.tile span { color:var(--ink2); font-size:.8em; }
.cols { display:grid; grid-template-columns:1fr 1fr; gap:12px;
  align-items:start; }
.card { background:var(--card); border-radius:10px; padding:10px 14px;
  min-width:0; }
.card figure { margin:0; }
.scroll { overflow-x:auto; }
table { border-collapse:collapse; font-size:.82em; }
th, td { border-bottom:1px solid var(--grid); padding:3px 8px;
  text-align:left; vertical-align:top; }
th { position:sticky; top:0; background:var(--bg); }
td.num { text-align:right; font-variant-numeric:tabular-nums; }
td.sc { text-align:center; white-space:nowrap; border-left:2px solid
  var(--bg); background:var(--nabg); font-variant-numeric:tabular-nums; }
td.sc.ok { background:var(--okbg); }
td.sc.warn { background:var(--warnbg); }
.st { display:inline-block; padding:1px 9px; border-radius:10px;
  font-weight:600; white-space:nowrap; background:var(--nabg); }
.st.ok { background:var(--okbg); box-shadow:inset 3px 0 var(--ok); }
.st.warn { background:var(--warnbg); box-shadow:inset 3px 0 var(--warn); }
.st.bad { background:var(--badbg); box-shadow:inset 3px 0 var(--bad); }
figure { margin:0; }
figure img { max-width:100%; height:auto; border-radius:4px; }
figcaption { color:var(--ink2); font-size:.8em; margin-top:4px; }
details > summary { cursor:pointer; color:var(--ink2); font-size:.9em;
  margin:6px 0; }
code { font-size:.9em; background:var(--card); padding:0 3px;
  border-radius:3px; }
pre { background:var(--card); padding:8px 12px; overflow-x:auto;
  font-size:.8em; border-radius:6px; }
p, li { max-width:90ch; }
.pbar { display:grid; grid-template-columns:150px 1fr 170px; gap:10px;
  align-items:center; margin:4px 0; font-size:.9em; }
.pname { font-weight:600; }
.obar { margin:12px 0 4px; }
.covgrid { display:grid; grid-template-columns:1fr 1fr; gap:4px 16px;
  align-items:start; margin-top:8px; }
.covgrid .cov { min-width:0; }
.covgrid h4 { font-size:.85em; font-weight:600; margin:6px 0 0; }
.covgrid figure { margin:4px 0; }
.covgrid img { width:100%; }
@media (max-width:700px) { .covgrid { grid-template-columns:1fr; } }
.obar .sbar { height:22px; }
.obar .lg { font-size:.85em; }
.pnum { color:var(--ink2); font-variant-numeric:tabular-nums; }
.sbar { display:flex; gap:2px; height:14px; }
.sbar i { display:block; min-width:2px; border-radius:2px; }
i.p-done { background:var(--ok); }
i.p-run { background:var(--warn); }
i.p-todo { background:var(--nabg); outline:1px solid var(--grid);
  outline-offset:-1px; }
.lg { font-size:.8em; margin-top:6px; color:var(--ink2); }
.lg span { white-space:nowrap; margin-right:14px; }
.lg i { width:10px; height:10px; border-radius:2px; display:inline-block;
  vertical-align:-1px; margin-right:4px; }
.card + .scroll { margin-top:10px; }
@media (max-width:900px) { .cols { grid-template-columns:1fr; } }
"""

STATES = {"fixed": "ok", "unchanged correct": "ok",
          "still wrong": "bad",
          "broken": "bad", "broken control": "bad", "failed": "bad",
          "needs review": "warn", "artefact removed, no call": "warn",
          "no call (low depth)": "",
          "artefact masked (low qual)": "warn"}


def esc(value) -> str:
  return html.escape("" if pd.isna(value) else str(value))


def chip(outcome: str) -> str:
  return f'<span class="st {STATES.get(outcome, "")}">' \
         f'{esc(outcome)}</span>'


def _cell(column: str, value) -> str:
  if column == "outcome":
    return f"<td>{chip(value)}</td>"
  if isinstance(value, str) and value[:1] in ("✓", "…", "~"):
    cls = {"✓": "ok", "…": "warn", "~": ""}[value[0]]
    return f'<td class="sc {cls}">{esc(value)}</td>'
  if isinstance(value, float):
    if pd.isna(value):
      return '<td class="num">–</td>'
    if "rate" in column or column.endswith(
        ("reads without flucut", "reads with flucut")) or \
        column.startswith("ci95") or "share" in column:
      return f'<td class="num">{value:.0%}</td>' if value <= 1 else \
          f'<td class="num">{value:,.0f}</td>'
    return f'<td class="num">{value:,.0f}</td>'
  if isinstance(value, (int,)) and not isinstance(value, bool):
    return f'<td class="num">{value:,}</td>'
  return f"<td>{esc(value)}</td>"


def table(df: pd.DataFrame, max_rows: int | None = None) -> str:
  head = "".join(f"<th>{esc(c)}</th>" for c in df.columns)
  rows = []
  for _, r in (df if max_rows is None else df.head(max_rows)).iterrows():
    rows.append("<tr>" + "".join(_cell(c, r[c]) for c in df.columns)
                + "</tr>")
  return f'<div class="scroll"><table><thead><tr>{head}</tr></thead>' \
         f'<tbody>{"".join(rows)}</tbody></table></div>'


def details(summary: str, content: str, open_: bool = False) -> str:
  return f'<details{" open" if open_ else ""}><summary>{esc(summary)}' \
         f'</summary>{content}</details>'


def card(content: str) -> str:
  return f'<div class="card">{content}</div>'


def figure(png: str, caption: str, alt: str) -> str:
  with open(png, "rb") as handle:
    data = base64.b64encode(handle.read()).decode()
  return f'<figure><img src="data:image/png;base64,{data}" ' \
         f'alt="{esc(alt)}"><figcaption>{caption}</figcaption></figure>'


def tiles(items: list[tuple[str, str]]) -> str:
  return '<div class="tiles">' + "".join(
      f'<div class="tile"><b>{esc(v)}</b><span>{esc(k)}</span></div>'
      for k, v in items) + "</div>"


def page(title: str, subtitle: str, top: str,
         sections: list[tuple[str, str, str]], refresh: int = 0) -> str:
  """<top> is shown under the title, without a heading; the sections
    are foldable and start folded."""
  toc = " · ".join(f'<a href="#{sid}">{esc(h)}</a>'
                   for sid, h, _ in sections)
  body = "".join(
      f'<details class="sec" id="{sid}">'
      f'<summary><h2>{esc(h)}</h2></summary>{content}</details>'
      for sid, h, content in sections)
  return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
{f'<meta http-equiv="refresh" content="{refresh}">' if refresh else ""}
<title>{esc(title)}</title><style>{CSS}</style></head>
<body><main><h1>{esc(title)}</h1><p class="sub">{subtitle}</p>
<p class="toc">{toc}</p>{top}{body}</main>
<script>
function openTarget() {{
  var t = document.getElementById(location.hash.slice(1));
  if (t && t.tagName === "DETAILS") t.open = true;
}}
window.addEventListener("hashchange", openTarget);
// the open sections stay open when the page reloads itself
var KEY = "report-open";
function saveOpen() {{
  var ids = [].map.call(document.querySelectorAll("details.sec[open]"),
                        function (d) {{ return d.id; }});
  try {{ sessionStorage.setItem(KEY, JSON.stringify(ids)); }} catch (e) {{}}
}}
try {{
  (JSON.parse(sessionStorage.getItem(KEY)) || []).forEach(function (id) {{
    var d = document.getElementById(id); if (d) d.open = true; }});
}} catch (e) {{}}
document.querySelectorAll("details.sec").forEach(function (d) {{
  d.addEventListener("toggle", saveOpen); }});
openTarget();
</script></body></html>"""
