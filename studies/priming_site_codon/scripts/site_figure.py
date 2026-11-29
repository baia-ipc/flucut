"""Draw the two codon shares of every run as one SVG, the runs grouped
by the dataset column of the setting `figure_group`.

Each run is a row with two bars: the share of the reads primed at the
site that carry the primer's codon, and the share of the reads
spanning the site that carry the template's codon. A run with no read
in a class gets no bar but a note, so that an absent measurement is not
read as a zero.

Usage: site_figure.py <site_codon_by_run.tsv> <out.svg>
"""

import collections
import sys

import site_lib

ROW = 13
PAD_TOP, PAD_LEFT, PAD_RIGHT = 56, 190, 150
BAR = 300
GROUP_GAP = 14
PRIMED = "#1f6fb4"
SPANNING = "#c2541c"


def esc(s):
  return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def header(width, height):
  return [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
      'viewBox="0 0 %d %d" font-family="Helvetica,Arial,sans-serif">'
      % (width, height, width, height),
      '<rect width="100%" height="100%" fill="white"/>',
      '<text x="10" y="22" font-size="13" font-weight="bold">'
      'The codon at the internal priming site, by run</text>',
      '<rect x="%d" y="30" width="9" height="9" fill="%s"/>'
      '<text x="%d" y="38" font-size="10">primed reads with the '
      'primer codon</text>' % (PAD_LEFT, PRIMED, PAD_LEFT + 13),
      '<rect x="%d" y="30" width="9" height="9" fill="%s"/>'
      '<text x="%d" y="38" font-size="10">spanning reads with the '
      'template codon</text>' % (PAD_LEFT + 230, SPANNING, PAD_LEFT + 243)]


def scale(height):
  out = []
  for pct in (0, 50, 100):
    x = PAD_LEFT + BAR * pct / 100.0
    out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#ddd"/>'
               % (x, PAD_TOP - 8, x, height - 34))
    out.append('<text x="%.1f" y="%d" font-size="9" fill="#666" '
               'text-anchor="middle">%d%%</text>' % (x, height - 22, pct))
  return out


def run_row(r, y):
  out = ['<text x="%d" y="%d" font-size="9" text-anchor="end" '
         'fill="#333">%s</text>' % (PAD_LEFT - 6, y + 8, esc(r["sample"]))]
  for pct, n, colour, dy in ((r["primed_pct"], r["primed_reads"], PRIMED, 1),
                             (r["spanning_pct"], r["spanning_reads"],
                              SPANNING, 6)):
    if pct == "-":
      out.append('<text x="%d" y="%d" font-size="7" fill="#999">no read in '
                 'this class</text>' % (PAD_LEFT + 2, y + dy + 4))
      continue
    w = BAR * float(pct) / 100.0
    out.append('<rect x="%d" y="%d" width="%.1f" height="4" fill="%s"/>'
               % (PAD_LEFT, y + dy, w, colour))
    out.append('<text x="%.1f" y="%d" font-size="7" fill="#555">%s</text>'
               % (PAD_LEFT + w + 3, y + dy + 4, n))
  return out


def main():
  rows = site_lib.read_tsv(sys.argv[1])
  key = site_lib.setting("figure_group")
  groups = collections.defaultdict(list)
  for r in rows:
    groups[r.get(key) or "-"].append(r)
  groups = sorted(groups.items())
  height = PAD_TOP + sum(ROW * len(g[1]) + GROUP_GAP for g in groups) + 40
  out = header(PAD_LEFT + BAR + PAD_RIGHT, height) + scale(height)
  y = PAD_TOP
  for name, rs in groups:
    out.append('<text x="4" y="%d" font-size="10" font-weight="bold">'
               '%s</text>' % (y + 1, esc(name)))
    for r in sorted(rs, key=lambda r: r["sample"]):
      out += run_row(r, y)
      y += ROW
    y += GROUP_GAP
  out.append('<text x="4" y="%d" font-size="9" fill="#666">The number '
             'beside each bar is the reads it was measured on.</text>'
             % (height - 8))
  out.append("</svg>")
  with open(sys.argv[2], "w") as f:
    f.write("\n".join(out) + "\n")


if __name__ == "__main__":
  main()
