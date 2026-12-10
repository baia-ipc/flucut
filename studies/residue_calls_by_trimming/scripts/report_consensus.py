"""The section of the report on the genome-wide comparison of the
consensus sequences: what changes beyond the site read, where, in which
direction, and whether it sits on one of flucut's markers."""

import pandas as pd

from report_figures import save_figure
from report_html import card, details, figure, table, tiles

PAIRS = [("trimming", "Trimming", "IRMA on the raw reads against IRMA on "
          "the reads of flucut, both on all eight segments"),
         ("deletion_reads", "Deletion reads", "IRMA on all the reads of "
          "flucut against IRMA on its 5' terminal reads only "
          "(consensus_by_deletion_handling, the arms with and without "
          "the deletion reads)")]
MARKER_COLUMNS = ["marker", "read_in_both", "read_only_after",
                  "read_only_before", "value_changed", "attention_before",
                  "attention_after", "attention_lost", "attention_gained",
                  "anchor_in_consensus_before", "anchor_in_consensus_after"]
CHANGE_COLUMNS = ["sample_id", "gene", "pos_before", "pos_after", "change",
                  "class", "protein", "residue", "aa_before", "aa_after",
                  "effect", "markers", "depth_before", "depth_after",
                  "internal_site", "site_reads", "verdict", "cause"]


def load(summary_dir: str) -> dict:
  def read(name):
    try:
      return pd.read_csv(f"{summary_dir}/{name}.tsv", sep="\t",
                         keep_default_na=False)
    except (FileNotFoundError, pd.errors.EmptyDataError):
      return pd.DataFrame()
  return {name: read(f"consensus_{name}") for name in
          ["changes", "by_sample", "by_segment", "markers",
           "marker_summary", "marker_reads", "provenance"]} | \
      {"table": read("marker_table")}


def key_numbers(data: dict) -> list[tuple]:
  """The tiles at the head of the section."""
  changes, by_sample = data["changes"], data["by_sample"]
  out = []
  for pair, name, _ in PAIRS:
    c = changes[changes.pair == pair] if len(changes) else changes
    s = by_sample[by_sample.pair == pair] if len(by_sample) else by_sample
    if not len(s):
      continue
    out.append((f"positions changed, {name.lower()}", f"{len(c):,}"))
    out.append((f"samples with a change, {name.lower()}",
                f"{int((s.changed_positions > 0).sum())} of {len(s)}"))
  return out


def by_segment_table(data: dict, pair: str) -> pd.DataFrame:
  seg = data["by_segment"]
  if not len(seg):
    return seg
  columns = ["gene", "samples_with_a_change", "changed_positions",
             "base_changed", "substitutions", "indels", "mixed_changed",
             "on_marker", "missense", "nonsense", "synonymous",
             "corrected", "cost"]
  out = seg[seg.pair == pair]
  if pair != "trimming":
    columns = [c for c in columns if c not in ("corrected", "cost")]
  return out[columns]


def changes_figure(data: dict, folder: str) -> str | None:
  """Changed positions per segment, by class, for both pairs."""
  seg = data["by_segment"]
  if not len(seg):
    return None
  import matplotlib.pyplot as plt
  import numpy as np
  genes = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
  fig, axes = plt.subplots(1, 2, figsize=(9, 3), sharey=True)
  for ax, (pair, name, _) in zip(axes, PAIRS):
    rows = seg[seg.pair == pair].set_index("gene")
    base = [int(rows.base_changed.get(g, 0)) for g in genes]
    mixed = [int(rows.mixed_changed.get(g, 0)) for g in genes]
    x = np.arange(len(genes))
    ax.bar(x, base, color="#0a72f5", label="base changed")
    ax.bar(x, mixed, bottom=base, color="#f8b02a",
           label="mixed-base call changed")
    ax.set_xticks(x)
    ax.set_xticklabels(genes)
    ax.set_title(name, fontsize=9)
  axes[0].set_ylabel("changed positions")
  axes[1].legend(loc="upper right")
  fig.tight_layout()
  return save_figure(fig, folder, "consensus_changes_by_segment")


def markers_html(data: dict, pair: str) -> str:
  """The markers of flucut for one pair."""
  summary = data["marker_summary"]
  if not len(summary):
    return ""
  rows = summary[summary.pair == pair][MARKER_COLUMNS]
  return table(rows)


def on_marker_text(data: dict, pair: str) -> str:
  changes = data["changes"]
  c = changes[changes.pair == pair] if len(changes) else changes
  if not len(c):
    return ""
  on = c[c.markers != ""]
  names = ", ".join(f"{k} ({v})" for k, v in
                    on.markers.value_counts().items()) or "none"
  return (f"<p>{len(on)} of {len(c)} changed positions lie in the window "
          f"of a marker: {names}. The other {len(c) - len(on)} lie "
          f"outside every marker of the table.</p>")


def pair_html(data: dict, pair: str, name: str, what: str) -> str:
  changes = data["changes"]
  c = changes[changes.pair == pair] if len(changes) else changes
  listed = c.sort_values(["sample_id", "segment", "pos_after"]) \
      if len(c) else c
  shown = listed[listed["class"] == "base_changed"][CHANGE_COLUMNS] \
      if len(listed) else listed
  body = [f'<p class="sub">{what}.</p>',
          table(by_segment_table(data, pair)),
          on_marker_text(data, pair),
          "<h3>The markers</h3>", markers_html(data, pair)]
  if len(shown):
    body.append(details(f"the {len(shown)} positions where another base "
                        f"is called (the mixed-base calls are in "
                        f"results/summary/consensus_changes.tsv)",
                        table(shown)))
  return "".join(body)


def consensus_html(data: dict, figures: str) -> str:
  """The whole section."""
  if not len(data["by_segment"]):
    return '<p class="sub">Not computed yet.</p>'
  png = changes_figure(data, figures)
  parts = [tiles(key_numbers(data))]
  if png:
    parts.append(card(figure(
        png, "Changed positions per segment, by class, for both pairs. "
        "A base changed is a different letter in the amended "
        "consensus; a mixed-base call changed is a different set of "
        "alleles at or above IRMA's threshold of 0.20.",
        "changes by segment")))
  for pair, name, what in PAIRS:
    parts.append(f"<h3>{name}</h3>")
    parts.append(pair_html(data, pair, name, what))
  parts.append(details("what counts as a change",
                       METHOD + table(data["provenance"])))
  return "".join(parts)


METHOD = """
<p>The plain consensus sequences of the two IRMA runs of a sample are
aligned segment by segment, and each column is read from the amended
consensus of both runs, which is what IRMA reports: a position with
fewer than 50 agreeing reads is N there, and a position whose second
allele reaches 0.20 carries an IUPAC code. A column counts as a change
when the two amended characters differ and neither is N (a change from
or to N is counted as low depth instead), and when no long gap or
segment end explains it. A change between two bases is a
<em>base changed</em>; a change in which an IUPAC code appears,
disappears or is replaced by another is a <em>mixed-base call
changed</em>. Residues are counted on the coding sequence of the
reference flucut chose for that sample, so that a frameshift in the
consensus does not shift them. A position lies on a marker when it is
inside the window whose value the marker reports; the marker values
themselves are read beside the conserved peptide flucut anchors them to,
found in the reference and carried to the consensus by the alignment.
Whether trimming corrected a position or cost it is decided by the reads
of the untrimmed run that run through it, against those primed within 10
bases of it (the window of the primer).</p>
"""
