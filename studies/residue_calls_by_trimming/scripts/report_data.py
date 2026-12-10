"""Numbers and tables of the report, from the tables of the collection."""

import pandas as pd

from predictions_eval.flucut_names import STORED_NAMES

import study_context as ctx
from outcomes import OUTCOMES, clopper_pearson

STAGES = [("no_flucut", "without flucut"), ("flucut", "with flucut")]


def load(summary_dir: str) -> dict:
  """The tables of the collection (summary_dir), the sheet's manifest
  and the rows of the sheet not analysed (resources of the dataset)."""
  def read(path, **kw):
    try:
      return pd.read_csv(path, sep="\t", **kw)
    except (ValueError, FileNotFoundError, pd.errors.EmptyDataError):
      return pd.DataFrame()
  return {
      "samples": read(f"{summary_dir}/samples.tsv",
                      keep_default_na=False, na_values=[""]),
      "progress": read(f"{summary_dir}/progress.tsv",
                       keep_default_na=False),
      "sites": read(f"{summary_dir}/site_calls.tsv"),
      "classes": read(f"{summary_dir}/flucut_classes.tsv").rename(
          columns={"cat_" + old: "cat_" + new
                   for old, new in STORED_NAMES.items()}),
      "subtypes": read(f"{summary_dir}/subtypes.tsv",
                       keep_default_na=False),
      "flucut_subtypes": read(f"{summary_dir}/flucut_subtypes.tsv",
                              keep_default_na=False),
      "coverage": read(f"{summary_dir}/ha_coverage.tsv.gz"),
      "agreement": read(f"{summary_dir}/coverage_agreement.tsv"),
      "skipped": read(ctx.resource("sample_sheet_skipped"),
                      dtype=str).fillna(""),
      "manifest": read(ctx.resource("sample_sheet_manifest"),
                       dtype=str).fillna("")}


def call_class(aa, rules) -> str:
  if not isinstance(aa, str) or not aa:
    return "no call"
  return aa if aa in (rules.true, rules.primed, rules.mixed) else "other"


def outcome_counts(samples: pd.DataFrame) -> pd.DataFrame:
  table = pd.crosstab(samples.role, samples.outcome)
  cols = [o for o in OUTCOMES if o in table.columns]
  table = table.reindex(columns=cols, fill_value=0)
  table["total"] = table.sum(axis=1)
  return table.reset_index()


def confusion(samples: pd.DataFrame, rules) -> pd.DataFrame:
  """Expected vs called amino acid, by role, without and with flucut."""
  calls_of = [rules.true, rules.primed, rules.mixed, "other", "no call"]
  rows = []
  for role in ["artefact", "control"]:
    part = samples[samples.role == role]
    for stage, label in STAGES:
      calls = part[f"{stage}_aa"].map(lambda a: call_class(a, rules))
      counts = calls.value_counts()
      rows.append({"role": role, "expected": rules.true,
                   "analysis": label}
                  | {c: int(counts.get(c, 0)) for c in calls_of}
                  | {"samples": len(part)})
  return pd.DataFrame(rows)


def rate(name: str, k: int, n: int, definition: str) -> dict:
  low, high = clopper_pearson(k, n)
  return {"measure": name, "successes": k, "samples": n,
          "rate": k / n if n else float("nan"), "ci95_low": low,
          "ci95_high": high, "definition": definition}


def performance(samples: pd.DataFrame, rules) -> pd.DataFrame:
  s = samples
  T, P, M = rules.true, rules.primed, rules.mixed
  art = s[s.role == "artefact"]
  ctl = s[s.role == "control"]
  # every sample IRMA calls the primed or the mixed residue without
  # flucut, controls too: the artefact is in their reads, whatever the
  # sheet says
  with_p = s[s.role.isin(["artefact", "control"]) &
             s.no_flucut_aa.isin([P, M]) & s.flucut_aa.notna()]
  art_any = art[art.flucut_aa.notna() & art.no_flucut_aa.notna()]
  ctl_t = ctl[(ctl.no_flucut_aa == T) & ctl.flucut_aa.notna()]
  not_analysed = ["failed", "artefact removed, no call",
                  "no call (low depth)", "artefact masked (low qual)"]
  return pd.DataFrame([
      rate("fix rate", int((with_p.flucut_aa == T).sum()), len(with_p),
           f"samples (artefact samples and controls) called {P} or {M} "
           f"without flucut: called {T} with flucut"),
      rate("artefact samples correct with flucut",
           int((art_any.flucut_aa == T).sum()), len(art_any),
           f"artefact samples with a call both ways: called {T} with "
           f"flucut"),
      rate("preservation rate", int((ctl_t.flucut_aa == T).sum()),
           len(ctl_t), f"controls called {T} without flucut: still {T} "
           f"with flucut"),
      rate("samples analysed",
           int((~s.outcome.isin(not_analysed)).sum()), len(s),
           "samples with a call at the site both without and with "
           "flucut")])


def summary_table(samples: pd.DataFrame, rules) -> pd.DataFrame:
  """The per-sample table of the report."""
  def origin(stage):
    o = samples[f"{stage}_origin"].fillna("")
    f = samples[f"{stage}_primer_fraction"]
    return [f"{a} ({b:.0%})" if a else "" for a, b in zip(o, f.fillna(0))]
  gene = ctx.site_spec()["gene"]
  out = pd.DataFrame({
      "run": samples.run, "barcode": samples.barcode,
      "host": samples.host.fillna(""), "role": samples.role,
      "expected aa": rules.true,
      "aa without flucut": samples.no_flucut_aa.fillna("–"),
      "aa with flucut": samples.flucut_aa.fillna("–"),
      "origin at site without flucut": origin("no_flucut"),
      "origin at site with flucut": origin("flucut"),
      f"{rules.primed} reads without flucut":
          samples[f"no_flucut_fraction_{rules.primed}"],
      f"{rules.primed} reads with flucut":
          samples[f"flucut_fraction_{rules.primed}"],
      f"{gene} median depth without flucut":
          samples.no_flucut_median_depth,
      f"{gene} median depth with flucut": samples.flucut_median_depth,
      "depth at site without flucut": samples.no_flucut_depth_at_codon,
      "depth at site with flucut": samples.flucut_depth_at_codon,
      "outcome": samples.outcome,
      "reason": samples.reason.fillna(""),
      "remarks": samples.remarks.fillna(""),
      "isolates": samples.isolates, "sample_id": samples.sample_id})
  order = {o: i for i, o in enumerate(
      ["still wrong", "broken control", "broken", "failed",
       "artefact removed, no call",
       "artefact masked (low qual)", "no call (low depth)",
       "needs review", "fixed", "unchanged correct"])}
  return out.sort_values(["role", "outcome", "run", "barcode"],
                         key=lambda c: c.map(order) if c.name == "outcome"
                         else c).reset_index(drop=True)


def not_analysed(skipped: pd.DataFrame) -> pd.DataFrame:
  with_run = skipped[~skipped.reason.str.startswith("no run or barcode")]
  return with_run[["sheet_row", "isolate", "sheet_aa", "run_sheet",
                   "barcode_sheet", "reason"]]
