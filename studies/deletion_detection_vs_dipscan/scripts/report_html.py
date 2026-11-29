"""HTML pieces of the report: one self-contained page (figures embedded),
readable in light and dark themes."""

import base64
import html

import pandas as pd

CSS = """
:root { --bg:#fcfcfb; --card:#f3f2ee; --ink:#0b0b0b; --ink2:#52514e;
  --grid:#e4e3df; --primary:#0a72f5; --accent:#f84a2a; --brand:#03215a; }
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) { --bg:#1a1a19; --card:#24241f;
    --ink:#f0efec; --ink2:#c3c2b7; --grid:#3a3936; --primary:#4d9bff;
    --accent:#ff6b4f; --brand:#9cc2ff; }
  :root:not([data-theme="light"]) figure img { background:#fcfcfb; }
}
body { background:var(--bg); color:var(--ink); margin:0;
  font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif; }
main { max-width:1280px; margin:0 auto; padding:20px 16px 56px; }
h1 { font-size:1.5em; margin:0 0 2px; color:var(--brand); }
h2 { font-size:1.15em; margin:0; display:inline; color:var(--brand); }
details.sec { border-top:2px solid var(--accent); margin-top:22px;
  padding-top:6px; }
details.sec > summary { cursor:pointer; margin:0 0 8px; list-style:none;
  display:block; user-select:none; }
details.sec > summary::-webkit-details-marker { display:none; }
details.sec > summary::before { content:"\\25b8"; color:var(--accent);
  display:inline-block; width:1.1em; }
details.sec[open] > summary::before { content:"\\25be"; }
a { color:var(--primary); }
.sub { color:var(--ink2); margin:0 0 8px; font-size:.9em; }
.toc { font-size:.9em; margin:6px 0 0; }
.tiles { display:flex; flex-wrap:wrap; gap:10px; margin:10px 0; }
.tile { background:var(--card); border-radius:10px; padding:8px 14px;
  min-width:140px; flex:1 1 140px; }
.tile b { display:block; font-size:1.5em; }
.tile span { color:var(--ink2); font-size:.8em; }
.scroll { overflow-x:auto; }
table { border-collapse:collapse; font-size:.82em; }
th, td { border-bottom:1px solid var(--grid); padding:3px 8px;
  text-align:left; vertical-align:top; }
th { position:sticky; top:0; background:var(--bg); }
td.num { text-align:right; font-variant-numeric:tabular-nums; }
figure { margin:0; }
figure img { max-width:100%; height:auto; border-radius:4px; }
figcaption { color:var(--ink2); font-size:.8em; margin-top:4px; }
details > summary { cursor:pointer; color:var(--ink2); font-size:.9em;
  margin:6px 0; }
code { font-size:.9em; background:var(--card); padding:0 3px;
  border-radius:3px; }
p, li { max-width:90ch; }
.small { font-size:.85em; color:var(--ink2); }
.diagram { max-width:100%; height:auto; }
.diagram text { fill:var(--ink); font:12px system-ui,sans-serif; }
.diagram .muted { fill:var(--ink2); font-size:11px; }
.diagram .box { fill:var(--card); stroke:var(--grid); }
"""


def esc(value) -> str:
  return html.escape("" if pd.isna(value) else str(value))


def _cell(column: str, value) -> str:
  if isinstance(value, bool):
    return f"<td>{'yes' if value else 'no'}</td>"
  if isinstance(value, float):
    if pd.isna(value):
      return '<td class="num">–</td>'
    if "share" in column or "fraction" in column or "minority" in column:
      return f'<td class="num">{value:.1%}</td>'
    if value != int(value):
      return f'<td class="num">{value:,.2f}</td>'
    return f'<td class="num">{value:,.0f}</td>'
  if isinstance(value, int):
    return f'<td class="num">{value:,}</td>'
  return f"<td>{esc(value)}</td>"


def table(df: pd.DataFrame, max_rows: int | None = None) -> str:
  head = "".join(f"<th>{esc(c)}</th>" for c in df.columns)
  rows = []
  for _, r in (df if max_rows is None else df.head(max_rows)).iterrows():
    rows.append("<tr>" + "".join(_cell(c, r[c]) for c in df.columns)
          + "</tr>")
  more = "" if max_rows is None or len(df) <= max_rows else \
    f'<p class="small">{len(df) - max_rows:,} more rows in the TSV.</p>'
  return f'<div class="scroll"><table><thead><tr>{head}</tr></thead>' \
     f'<tbody>{"".join(rows)}</tbody></table></div>{more}'


def details(summary: str, content: str, open_: bool = False) -> str:
  return f'<details{" open" if open_ else ""}><summary>{esc(summary)}' \
     f'</summary>{content}</details>'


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
    sections: list[tuple[str, str, str]]) -> str:
  """<top> is shown under the title; the sections are foldable, the
    first two given open."""
  toc = " · ".join(f'<a href="#{sid}">{esc(h)}</a>'
          for sid, h, _ in sections)
  body = "".join(
    f'<details class="sec" id="{sid}"{" open" if i < 2 else ""}>'
    f'<summary><h2>{esc(h)}</h2></summary>{content}</details>'
    for i, (sid, h, content) in enumerate(sections))
  return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title><style>{CSS}</style></head>
<body><main><h1>{esc(title)}</h1><p class="sub">{subtitle}</p>
<p class="toc">{toc}</p>{top}{body}</main>
<script>
function openTarget() {{
 var t = document.getElementById(location.hash.slice(1));
 if (t && t.tagName === "DETAILS") t.open = true;
}}
window.addEventListener("hashchange", openTarget);
var KEY = "dipscan-open";
function saveOpen() {{
 var ids = [].map.call(document.querySelectorAll("details.sec[open]"),
            function (d) {{ return d.id; }});
 try {{ sessionStorage.setItem(KEY, JSON.stringify(ids)); }} catch (e) {{}}
}}
try {{
 var saved = JSON.parse(sessionStorage.getItem(KEY));
 if (saved) document.querySelectorAll("details.sec").forEach(function (d) {{
  d.open = saved.indexOf(d.id) >= 0; }});
}} catch (e) {{}}
document.querySelectorAll("details.sec").forEach(function (d) {{
 d.addEventListener("toggle", saveOpen); }});
openTarget();
</script></body></html>"""
