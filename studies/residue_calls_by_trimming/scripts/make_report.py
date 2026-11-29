"""Build the report: flucut_report.html, with each figure as PDF and PNG
(figures/) and each table as TSV (tables/).

Usage: make_report.py <summary-dir> <report-dir>
"""

import os
import sys
from datetime import datetime

import report_data as rd
import report_figures as rf
import report_consensus as rc
import study_context as ctx
from collect_results import rules as make_rules
from report_coverage import coverage_html
from report_html import card, details, figure, page, table, tiles
from report_methods import methods_html
from report_text import (captions, failures_intro, key_tiles,
                         outcomes_bar, progress_html, runs_html,
                         selection_text, subtypes_html)

REPORT = "flucut_report.html"
PROBLEMS = ["still wrong", "broken control", "broken", "failed",
            "artefact removed, no call", "artefact masked (low qual)",
            "no call (low depth)", "needs review"]


def write_tsv(df, folder, name):
  os.makedirs(folder, exist_ok=True)
  df.to_csv(os.path.join(folder, f"{name}.tsv"), sep="\t", index=False)


def problems_of(summary):
  """The samples to look at: not fixed or unchanged, and the artefact
  samples in which the run does not reproduce the artefact."""
  return summary[summary.outcome.isin(PROBLEMS)
                 | ((summary.outcome == "unchanged correct")
                    & (summary.role == "artefact"))]


def write_tables(d, rules, tabs):
  s = d["samples"]
  summary = rd.summary_table(s, rules)
  sel = selection_text(d["manifest"], s, rules)
  not_selected = sel["not_selected"][["sample_id", "isolate", "role",
                                      "selection"]] \
      if len(sel["not_selected"]) else sel["not_selected"]
  tables = {"outcome_counts": rd.outcome_counts(s),
            "confusion": rd.confusion(s, rules),
            "performance": rd.performance(s, rules),
            "samples": summary, "progress": d["progress"],
            "failures_and_edge_cases": problems_of(summary),
            "not_analysed": rd.not_analysed(d["skipped"]),
            "not_selected": not_selected,
            "read_classes": d["classes"], "subtypes": d["subtypes"],
            "flucut_subtypes": d["flucut_subtypes"]}
  for name, df in tables.items():
    write_tsv(df, tabs, name)
  return tables, sel


def plots_html(d, tables, rules, figs):
  s, cap = d["samples"], captions(rules)
  pngs = {"outcomes": rf.save_figure(
              rf.outcome_bars(tables["outcome_counts"], rules), figs,
              "outcome_counts"),
          "slopes": rf.save_figure(rf.primed_fraction_slopes(s, rules),
                                   figs, "primed_fraction_before_after")}
  if not d["subtypes"].empty:
    pngs["subtypes"] = rf.save_figure(rf.subtype_counts(d["subtypes"]),
                                      figs, "subtype_counts")
  if not d["classes"].empty:
    pngs["classes"] = rf.save_figure(rf.read_classes(d["classes"], s),
                                     figs, "read_classes")
  cols = "".join(card(figure(pngs[k], cap[k], k)) for k in
                 ["outcomes", "slopes", "classes"] if k in pngs)
  subtype_plot = figure(pngs["subtypes"], cap["subtypes"],
                        "subtype counts") if "subtypes" in pngs else ""
  return f'<div class="cols">{cols}</div>', subtype_plot


def sections_of(d, tables, rules, plots, subtype_plot, summary_dir,
                outdir, sel):
  s, figs = d["samples"], f"{outdir}/figures"
  summary, skipped = tables["samples"], tables["not_analysed"]
  problems = tables["failures_and_edge_cases"]
  no_info = int(d["skipped"].reset_index(drop=True).reason.str.startswith(
      "no run or barcode").sum())
  shown = summary[["run", "barcode", "role", "aa without flucut",
                   "aa with flucut", f"{rules.primed} reads without flucut",
                   f"{rules.primed} reads with flucut",
                   "depth at site without flucut",
                   "depth at site with flucut", "outcome", "reason"]]
  not_selected = tables["not_selected"]
  first = ctx.dataset().samples[0]
  return [
      ("progress", "Progress", progress_html(d["progress"])),
      ("summary", "Results by sample", table(shown)),
      ("performance", "Performance",
       '<div class="cols">' + card("<h3>Called amino acid at the site "
       f"(expected: {rules.true})</h3>" + table(tables["confusion"]))
       + card("<h3>Rates (95% CI, exact binomial)</h3>"
              + table(tables["performance"])) + "</div>"),
      ("subtypes", "Subtype", subtypes_html(
          d["subtypes"], subtype_plot, d["flucut_subtypes"])),
      ("plots", "Plots", plots),
      ("coverage", "Coverage by sample",
       coverage_html(summary, d["coverage"],
                     os.path.join(figs, "coverage"))),
      ("consensus", "The whole genome, before and after",
       rc.consensus_html(rc.load(summary_dir), figs)),
      ("runs", "flucut reports of the runs", runs_html(s, outdir)),
      ("failures", "Failures and edge cases",
       failures_intro(problems) +
       table(problems.drop(columns=["isolates"]))
       if len(problems) else "<p class=\"sub\">None.</p>"),
      ("skipped", "Samples not analysed", details(
          f"{len(skipped)} rows of the sheet with run information could "
          f"not be analysed; {no_info} rows have no run or barcode",
          table(skipped)) + (details(
              f"{len(not_selected)} control barcodes not selected",
              table(not_selected)) if len(not_selected) else "")),
      ("methods", "Methods", methods_html(
          first, len(s), int((s.baseline_reused == "yes").sum()),
          int((s.reads_source == "porechop").sum()), sel["methods"]))]


def make_report(summary_dir, outdir):
  d = rd.load(summary_dir)
  rules = make_rules()
  tabs = f"{outdir}/tables"
  tables, sel = write_tables(d, rules, tabs)
  plots, subtype_plot = plots_html(d, tables, rules, f"{outdir}/figures")
  s = d["samples"]
  top = tiles(key_tiles(s, tables["performance"], rules)) + outcomes_bar(s)
  sections = sections_of(d, tables, rules, plots, subtype_plot,
                         summary_dir, outdir, sel)
  done = ctx.dataset().meta.get("processed_with") or {}
  built = datetime.now().strftime("%Y-%m-%d %H:%M")
  html = page(ctx.settings()["title"],
              f"{ctx.dataset().name} · built {built} · flucut commit "
              f"{str(done.get('flucut_commit', ''))[:7]}", top, sections)
  path = os.path.join(outdir, REPORT)
  with open(path, "w") as handle:
    handle.write(html)
  print(f"report written to {path}", file=sys.stderr)


if __name__ == "__main__":
  make_report(sys.argv[1], sys.argv[2])
