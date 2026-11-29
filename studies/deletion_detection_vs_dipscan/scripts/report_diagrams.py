"""Inline SVG diagram of the report (theme colours from the page CSS):
the simulated deletions along their segments."""


def deletions(table):
  """Each simulated genome: its segment as a bar, the deleted bases
    filled. <table>: the deletions with segment_length."""
  table = table[table["segment_length"] > 0].sort_values("deletion_length")
  left, scale, row = 250, 0.25, 22
  out = []
  for i, r in enumerate(table.itertuples()):
    y = 8 + i * row
    first, last = (int(v) for v in r.positions.split("-"))
    out.append(f'<text x="0" y="{y + 11}">{r.genome} {r.subtype} '
         f'{r.segment.split("_")[-1]}</text>')
    out.append(f'<rect class="box" x="{left}" y="{y}" '
         f'width="{r.segment_length * scale}" height="14" rx="3"/>')
    out.append(f'<rect x="{left + (first - 1) * scale}" y="{y}" '
         f'width="{max((last - first + 1) * scale, 2)}" '
         f'height="14" style="fill:var(--ink)"/>')
    where = "" if r.coordinates == "reference" else \
        " · position on the consensus"
    x = left + r.segment_length * scale + 10
    out.append(f'<text class="muted" x="{x}" '
         f'y="{y + 11}">{r.positions} · {r.deletion_length} nt · '
         f'{r.substitutions} substitutions'
         f'{where}'
         '</text>')
  height = 16 + len(table) * row
  return (f'<svg class="diagram" viewBox="0 0 1260 {height}" width="1260" '
      f'role="img" aria-label="the simulated deletions">'
      f'{"".join(out)}</svg>')
