"""The coverage of the gene of each sample in the report: one plot per sample,
two per row. The depth measured by mapping every
read (the classifier's mapping) is stacked by read origin, in the colours of
flucut's reports; lines show the depth flucut predicts without mapping
and the depth of the IRMA runs without and with flucut."""

import os
import re

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

import study_context as ctx
from sample_runner.cds_alignment import reference_cds
from outcomes import CLASS_COLOURS
from report_figures import INK, plt, save_png
from report_html import chip, esc, figure

ORIGINS = [("terminal", "full", "full template"),
           ("internal_5p", "internal_5p", "internally primed (5')"),
           ("internal_3p", "internal_3p", "internally primed (3')"),
           ("deletion", "deletion", "internal deletion"),
           ("no_primer", "no_primer", "no primer"),
           ("fragment", "fragment", "fragment")]
LINES = [("predicted_total", INK, ":", "flucut prediction"),
         ("irma_no_flucut", "#eb6834", "--", "IRMA wo flucut"),
         ("irma_flucut", "#008300", "-", "IRMA with flucut")]


def site_positions(coverage: pd.DataFrame) -> dict:
  """Position of the residue of the site on the reference of each
  sample: the references are those of the resource
  classifier_reference_panel, the residue is found by the setting
  `site_motif` (a pattern of the protein) and the residue's place in
  it."""
  references = ctx.resource("classifier_reference_panel", True)
  spec = ctx.site_spec()
  pattern = ctx.settings()["site_motif"]
  index = spec["residue"] - spec["motif"][0]
  seqs = {r.id: str(r.seq).upper() for r in
          SeqIO.parse(references, "fasta")}
  by_ref = {}
  for ref in coverage.reference.unique():
    if ref not in seqs:
      continue
    cds = reference_cds(references, ref)
    offset = seqs[ref].find(cds)
    m = re.search(pattern, str(Seq(cds).translate()))
    if offset >= 0 and m:
      by_ref[ref] = offset + 3 * (m.start() + index) + 2
  refs = coverage.drop_duplicates("sample_id").set_index(
      "sample_id").reference
  return {sid: by_ref[ref] for sid, ref in refs.items() if ref in by_ref}


def sample_figure(cov: pd.DataFrame, site: int | None):
  """The coverage of one sample."""
  residue = ctx.site_spec()["residue"]
  fig, ax = plt.subplots(figsize=(4.5, 1.2))    # small: 100 plots
  pos = cov.position
  ax.stackplot(pos, *[cov[f"measured_{key}"] for key, _, _ in ORIGINS],
               colors=[CLASS_COLOURS[c] for _, c, _ in ORIGINS],
               linewidth=0)
  for col, colour, style, _ in LINES:
    if col in cov:
      ax.plot(pos, cov[col], color=colour, linestyle=style,
              linewidth=1.2)
  if site:
    ax.axvline(site, color=INK, linewidth=0.8, linestyle=":")
    ax.text(site, ax.get_ylim()[1] * 0.97, f" aa {residue}", fontsize=6,
            color=INK, va="top")
  ax.tick_params(labelsize=6)
  ax.set_ylabel("depth", fontsize=7)
  ax.set_xlabel(f"position on the {ctx.site_spec()['gene']} reference "
                "(nt)", fontsize=7)
  ax.set_ylim(bottom=0)
  ax.set_xlim(pos.min(), pos.max())
  fig.tight_layout()
  return fig


def legend() -> str:
  """The colours and lines of the plots, once for all of them."""
  areas = "".join(f'<span><i style="background:{CLASS_COLOURS[c]}">'
                  f"</i>{esc(label)}</span>" for _, c, label in ORIGINS)
  lines = "".join(
      f'<span><i style="background:none;border-top:2px '
      f'{"dotted" if s == ":" else "dashed" if s == "--" else "solid"} '
      f'{colour};height:0;width:16px"></i>{esc(label)}</span>'
      for _, colour, s, label in LINES)
  return (f'<div class="lg">Depth measured by mapping every read, by '
          f"origin: {areas} · lines: {lines} · dotted vertical line: "
          f"aa {ctx.site_spec()['residue']}</div>")


def coverage_html(summary: pd.DataFrame, coverage: pd.DataFrame,
                  folder: str) -> str:
  """The plot of the coverage of each sample of <summary>, in its
    order, under its name and outcome."""
  if coverage.empty:
    return "<p>No coverage.</p>"
  os.makedirs(folder, exist_ok=True)
  sites = site_positions(coverage)
  have = set(coverage.sample_id)
  boxes = []
  for _, r in summary.iterrows():
    sid = r.sample_id
    head = (f"{esc(r.run)} {esc(r.barcode)} · {esc(r.role)} · "
            f"{chip(r.outcome)}")
    if sid not in have:
      boxes.append(f'<div class="cov"><h4>{head}</h4>'
                   "<p>No coverage.</p></div>")
      continue
    png = save_png(sample_figure(coverage[coverage.sample_id == sid],
                                 sites.get(sid)),
                   folder, sid.replace("/", "_"))
    boxes.append(f'<div class="cov"><h4>{head}</h4>'
                 f"{figure(png, '', f'coverage of {sid}')}</div>")
  return legend() + f'<div class="covgrid">{"".join(boxes)}</div>'
