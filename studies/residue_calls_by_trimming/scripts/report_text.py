"""Text of the report that depends on the results: the numbers at the
top, the outcome bar, the captions, the progress and the subtype
section."""

import os

import pandas as pd

import study_context as ctx

from outcomes import COLOURS, OUTCOMES
from report_html import card, details, esc, table
from subtypes import agreement_counts, disagreements


def _pct(x: float) -> str:
  return "–" if pd.isna(x) else f"{x:.0%}"


def _n(count: int, noun: str) -> str:
  return f"{count} {noun}{'' if count == 1 else 's'}"


def _ci(row: pd.Series) -> str:
  return f"{_pct(row.rate)} (95% CI {_pct(row.ci95_low)}–" \
         f"{_pct(row.ci95_high)})"


def key_tiles(s: pd.DataFrame, perf: pd.DataFrame, rules) -> list:
  """The numbers shown at the top of the report: the samples and the
    two rates (their denominators are only the samples they apply to;
    the bar of outcomes_bar shows every sample)."""
  p = perf.set_index("measure")
  fix, keep = p.loc["fix rate"], p.loc["preservation rate"]
  return [("samples", f"{len(s)}"),
          (f"fix rate: samples {rules.primed} or {rules.mixed} → "
             f"{rules.true}", _rate(fix)),
          (f"preservation rate: controls {rules.true} → {rules.true}",
           _rate(keep))]


def _rate(row: pd.Series) -> str:
  """'100% (74/74)'."""
  k, n = int(row.successes), int(row.samples)
  return f"{k / n:.0%} ({k}/{n})" if n else "–"


def outcomes_bar(s: pd.DataFrame) -> str:
  """Every sample in one stacked bar, a part per outcome, with the
    counts in the legend (they add up to the number of samples)."""
  from report_html import esc
  counts = s.outcome.value_counts()
  n = len(s)
  parts, names = [], []
  for o in OUTCOMES:
    k = int(counts.get(o, 0))
    if not k:
      continue
    roles = s[s.outcome == o].role.value_counts()
    detail = ", ".join(f"{int(v)} {r}" for r, v in
                       sorted(roles.items())) \
        if len(roles) > 1 else ""
    label = f"{o} <b>{k}</b>" + (f" ({esc(detail)})" if detail else "")
    parts.append(f'<i style="flex:{k};background:{COLOURS[o]}" '
                 f'title="{esc(o)}: {k} of {n}"></i>')
    names.append(f'<span><i style="background:{COLOURS[o]}"></i>'
                 f"{label}</span>")
  return (f'<div class="obar"><div class="sbar">{"".join(parts)}</div>'
          f'<div class="lg">{"".join(names)} · total <b>{n}</b></div>'
          "</div>")


def captions(rules) -> dict:
  return {
      "outcomes": "Outcome of each sample, by role.",
      "slopes": f"Share of reads with {rules.primed} ({rules.codons[1]}) "
      "at the site, without and with flucut: one line per sample.",
      "subtypes": "Samples of each subtype, as the sheet, flucut and "
      "IRMA name it.",
      "classes": "Classes of the reads written by flucut, by sample: "
      "shares of the reads written (top) and read counts (bottom), in "
      "the same order."}


def _step_bar(step: str, values: pd.Series) -> str:
  """A stacked bar of a step: done and to do."""
  n = len(values)
  done = int(values.str.startswith("✓").sum())
  parts = "".join(
      f'<i class="{cls}" style="flex:{k}" title="{k} {name}"></i>'
      for cls, k, name in [("p-done", done, "done"),
                           ("p-todo", n - done, "to do")] if k)
  return (f'<div class="pbar"><span class="pname">{step}</span>'
          f'<div class="sbar">{parts}</div><span class="pnum">'
          f'<b>{done}</b> / {n}</span></div>')


def progress_html(progress: pd.DataFrame) -> str:
  """Steps of each sample: a bar per step and the table (done: ✓ and
  the time taken)."""
  from progress import STEPS
  from report_html import table
  if progress.empty:
    return "<p>No sample to show.</p>"
  bars = "".join(_step_bar(step, progress[step]) for step in STEPS)
  legend = ('<div class="lg"><span><i class="p-done"></i>done (time '
            'taken)</span><span><i class="p-todo"></i>to do</span></div>')
  return f'<div class="card">{bars}{legend}</div>' + table(progress)


def runs_html(samples: pd.DataFrame, report_dir: str) -> str:
  """Links to the flucut report and dashboard of each run whose
  analysed barcodes flucut ran on together: <run>/flucut_batch/ of the
  resource run_reports, linked from <report_dir>."""
  base = ctx.resource("run_reports")
  if not base:
    return "<p class=\"sub\">No run reports are given.</p>"
  rows = []
  for run, part in samples.groupby("run"):
    folder = os.path.join(base, run, "flucut_batch")
    if len(part) < 2:
      continue
    done = os.path.exists(os.path.join(folder, "flucut_report.html"))
    rel = os.path.relpath(folder, report_dir)
    links = (f'<a href="{rel}/flucut_report.html">report</a> · '
             f'<a href="{rel}/flucut_dashboard.html">dashboard</a>'
             if done else '<span class="sub">not run yet</span>')
    rows.append(f"<tr><td>{run}</td><td class=\"num\">{len(part)}"
                f"</td><td>{links}</td></tr>")
  if not rows:
    return "<p class=\"sub\">No run with two analysed barcodes.</p>"
  return ('<p class="sub">flucut on the analysed barcodes of each run '
          'together, as it is used on a run.</p><div class="scroll">'
          '<table><thead><tr><th>run</th><th>barcodes</th><th>flucut'
          '</th></tr></thead><tbody>' + "".join(rows) +
          "</tbody></table></div>")


def failures_intro(problems: pd.DataFrame) -> str:
  counts = problems.outcome.value_counts()
  parts = ", ".join(f"{n} {o}" for o, n in counts.items())
  return f'<p class="sub">{parts or "none"}.</p>'


def selection_text(manifest: pd.DataFrame, s: pd.DataFrame,
                   rules) -> dict:
  """How the analysed samples were chosen, from the manifest columns
  'selected' and 'selection'; the words of `selection` are the
  settings `selection_labels`."""
  labels = ctx.settings()["selection_labels"]
  m = manifest.drop_duplicates("sample_id")
  if "selected" not in m:
    return {"methods": "", "not_selected": m.iloc[:0], "n_controls": 0}
  artefact, spare = labels["artefact"], labels["spare_control"]
  picked = m[m.selected == "yes"]
  n_art = int((picked.selection == artefact).sum())
  n_ctl = int((picked.selection != artefact).sum())
  available = int((m.selection == spare).sum()) + n_ctl
  extra = s[(s.selection == spare)] if "selection" in s else s.iloc[:0]
  years = sorted({r[:4] for r in picked[picked.selection !=
                                        artefact].run_dir})
  span = f"{years[0]}–{years[-1]}" if years else ""
  extra_text = (f" {len(extra)} more controls, run before the selection "
                f"was made, are included as well.") if len(extra) else ""
  methods = (
      f"<p><b>Samples.</b> All {n_art} artefact samples (only "
      f"{rules.primed} isolates on the barcode) and {n_ctl} of "
      f"{available} controls, from runs spread over "
      f"{span}.{extra_text} Barcodes with both "
      f"{rules.primed} and {rules.true} isolates are left out.</p>")
  not_selected = m[(m.selection == spare) &
                   ~m.sample_id.isin(s.sample_id)]
  return {"methods": methods, "not_selected": not_selected,
          "n_controls": n_ctl + len(extra)}


def subtypes_html(subtypes: pd.DataFrame, plot: str = "",
                  named: pd.DataFrame | None = None) -> str:
  """The subtype section: how often flucut, IRMA and the sheet name the
    same subtype, the samples where they do not, and the full table."""
  if subtypes.empty:
    return "<p>No subtypes collected.</p>"
  counts = agreement_counts(subtypes)
  odd = disagreements(subtypes).drop(columns="sample_id")
  how = ""
  if named is not None and not named.empty:
    # (read back from a table, a version such as 0.1 comes as a number)
    version = ", ".join(
        dict.fromkeys(named["flucut_version"].dropna().astype(str)))
    references = ", ".join(
        dict.fromkeys(named["reference_set"].dropna().astype(str)))
    how = (f" The subtypes here are those of {esc(version)}, named "
           f"against the references {esc(references)}.")
  intro = ("<p class=\"sub\">flucut names the subtype by mapping the "
           "reads to its references; IRMA names it by the HA and NA "
           "references it settles on, read from its output file "
           "names. The sheet gives the subtype of the isolates of a "
           "barcode. Each tool can name only the subtypes its "
           "references cover, so a sample of a subtype which is "
           "missing from the set is named after the closest reference "
           f"in it.{how}</p>")
  body = card("<h3>Sources naming the same subtype</h3>" + table(counts))
  if len(odd):
    body += card(f"<h3>{_n(len(odd), 'sample')} where the sources "
                 f"differ</h3>" + table(odd))
  else:
    body += card("<h3>Samples where the sources differ</h3>"
                 "<p class=\"sub\">None: every sample with a subtype "
                 "from more than one source has the same one "
                 "everywhere.</p>")
  return intro + (card(plot) if plot else "") + \
      '<div class="cols">' + body + "</div>" + details(
      f"the subtype of each of the {len(subtypes)} samples",
      table(subtypes.drop(columns="sample_id")))
