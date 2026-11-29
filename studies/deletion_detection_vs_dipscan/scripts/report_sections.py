"""The sections of the report: what is shown, a figure, and the tables
folded under it. Numbers come from the tables."""

import os

import report_diagrams as dg
import report_figures as rf
import report_figures_reads as rr
from report_data import main_dataset
from report_html import details, esc, figure, table, tiles


def cap(text: str) -> str:
  return f'<p class="small">{text}</p>'


def top(all_stats: dict) -> str:
  items = []
  for name, s in all_stats.items():
    items += [
      (f"{name}: samples · read pairs each",
       f"{s['samples']} · {s['read_pairs']:,}"),
      ("DIPScan selects the simulated deletion",
       f"{s['dipscan_found']} of {s['positives']}"),
      ("flucut: ≥ 10 deletion reads at its junction",
       f"{s['flucut_10']} of {s['positives']}"),
      ("DIPScan: samples with a breakpoint not simulated",
       f"{s['dipscan_false']}"),
      ("DIPScan's junction reads in flucut's class deletion",
       f"{s['junction_deletion']:.0%}"),
      ("reads in which flucut reports a primer",
       f"{s['primer_share']:.0%}"),
    ]
  return tiles(items)


def _folded(data: dict, kind: str, title: str) -> str:
  return "".join(details(f"{title}, {name}", table(data[kind][name]))
                 for name in main_dataset(data))


def _not_compared(data: dict) -> str:
  """the genomes whose deletion is known only on a consensus"""
  rows = data["deletions"]
  rows = rows[rows["coordinates"] != "reference"]
  if rows.empty:
    return ""
  names = ", ".join(f"{g} ({n} nt)" for g, n in
                    zip(rows["genome"], rows["deletion_length"]))
  return (f" The deletions known only on the consensus of the sample are "
          f"shown but not summarised: {names}.")


def detection(data, folder):
  png = rf.detection(main_dataset(data), folder)
  return (figure(png, "Each cell is one sample. Left: reads with the "
                 "junction of the simulated deletion (within 20 nt) "
                 "counted by DIPScan, framed where it selects the deletion "
                 "(at least 100 reads and its other filters); a red dot "
                 "marks a selected breakpoint which was not simulated. "
                 "Middle: reads flucut puts in the class "
                 "<code>deletion</code> which have that junction; flucut "
                 "makes no call. Right: flucut's other deletion reads. "
                 "Column 0: samples without the deletion. Genomes by "
                 "deletion length." + _not_compared(data),
                 "deletion detected")
          + _folded(data, "by_share", "By simulated share (deletions on "
                                      "the reference)")
          + _folded(data, "by_deletion", "By deletion"))


def positions(data, folder):
  shown = main_dataset(data)
  png = rf.positions(shown, folder)
  widths = [w for t in shown.values() for w in t["flucut_gap_resolution"]]
  return figure(png, "DIPScan reports the breakpoints to the base. flucut "
                "writes no junction table: its positions are the ends of "
                "the gap in the depth of the deletion reads, known to one "
                f"bin ({min(widths)} to {max(widths)} nt here). Samples "
                "whose deletion is on the reference, where the tool "
                "reports a position.", "junction positions")


def shares(data, folder):
  png = rf.shares(main_dataset(data), folder)
  return figure(png, "Left: DIPScan's estimated proportion of DelVG "
                "against the simulated share of deletion reads, one line "
                "per genome. Right: the share of the segment's depth from "
                "flucut's deletion reads; on reads shorter than the "
                "segment only the reads which cross the junction are "
                "deletion reads.", "share of deletion genomes")


def agreement(data, folder):
  png = rr.agreement(main_dataset(data), folder)
  return figure(png, "The reads aligned across the simulated junction in "
                "DIPScan's BAM, by the class flucut gives them. The reads "
                "in <code>internal</code> are those in which flucut "
                "reports a primer.", "junction reads by class")


def primers(data, folder, all_stats):
  png = rr.primers(main_dataset(data), folder)
  exact = sum(s["exact_termini"] for s in all_stats.values())
  return (cap(f"Reads with a conserved segment terminus (Uni12 or Uni13, "
              f"either strand, exact match) in all samples: {exact:,}.")
          + figure(png, "One point per sample: the share of the reads in "
                   "which flucut reports a primer, and the share it puts "
                   "in the class <code>internal</code>.", "primer calls"))


def depth(data):
  folder = os.path.join(data["results"], "report", "figures", "depth")
  parts = [cap("Depth along the segment with the deletion, log scale; one "
               "panel per simulated share. flucut's depth is in 200 bins "
               "per segment.")]
  shown = next(iter(main_dataset(data)), "")
  links = []
  for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
    if not name.endswith(".png"):
      continue
    stem = name[:-4]
    subset = data["subset_of_figure"].get(stem, "")
    if subset == shown or data["single"].get(subset):
      parts.append(details(stem, figure(os.path.join(folder, name), "",
                                        f"depth {stem}")))
    else:
      links.append(f'<a href="figures/depth/{name}">{esc(stem)}</a>')
  if links:
    parts.append(details(f"The other {len(links)} figures (PNG files)",
                         '<p class="small">' + " · ".join(links) + "</p>"))
  return "".join(parts)


def _subset_sentence(all_stats: dict) -> str:
  parts = [f"{name} ({s['read_pairs']:,} read pairs per sample): DIPScan "
           f"selects the deletion in {s['dipscan_found']} of "
           f"{s['positives']} samples, positions within "
           f"{s['dipscan_position_error']:.0f} nt, median error of its "
           f"proportion {100 * s['estimate_error']:.0f} points, "
           f"{s['dipscan_false']} samples with a breakpoint not simulated; "
           f"flucut has 10 or more deletion reads at the junction in "
           f"{s['flucut_10']}, reports a primer in {s['primer_share']:.1%} "
           f"of the reads and calls {s['internal_share']:.1%} internally "
           f"primed." for name, s in all_stats.items()]
  return cap(" ".join(parts) + " The figures of the other sections show "
             "one subset.")


def depth_effect(data, folder, all_stats):
  png = rf.depth_effect(data["depths"], folder)
  return (_subset_sentence(all_stats)
          + figure(png, "Number of genomes (deletions on the reference) in "
                   "which the deletion is found, by simulated share, in "
                   "each subset of the same genomes.",
                   "effect of the read number")
          + details("The comparison by share and subset",
                    table(data["depths"])))


def datasets(data):
  rows = (data["samples"].groupby("subset", sort=False)
          .agg(samples=("sample", "count"), genomes=("genome", "nunique"))
          .reset_index())
  pairs = {n: int(t["read_pairs"].median())
           for n, t in data["datasets"].items()}
  rows["read_pairs_per_sample"] = [pairs.get(n, "not run")
                                   for n in rows["subset"]]
  return (cap(esc(data["description"])) + table(rows)
          + dg.deletions(data["deletions"])
          + cap("Filled: the deleted bases."))
