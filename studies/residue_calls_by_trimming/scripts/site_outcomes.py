"""The outcome of each sample at the site, with the reason and the
remarks on doubtful results."""

import pandas as pd

import study_context as ctx
from progress import missing_steps
from sample_inputs import read_quality


def _reads_at_site(row, rules, stage):
  """the reads at the site of one assembly, None where one is missing"""
  reads = {k: row.get(f"{stage}_{k}") for k in
           ("reads_at_codon", f"fraction_{rules.true}",
            f"fraction_{rules.primed}")}
  return None if any(pd.isna(v) for v in reads.values()) else reads


def _low_quality_partly_removed(row, srow, before, rules):
  """An artefact sample, the primed residue without flucut, no call with
  flucut but mostly the true residue at the site, on reads of low
  quality."""
  q = read_quality(srow)
  n = row.get("flucut_reads_at_codon")
  true = row.get(f"flucut_fraction_{rules.true}")
  primed = row.get(f"flucut_fraction_{rules.primed}")
  return row.role == "artefact" and before == rules.primed and \
      q is not None and q < rules.low_read_quality and pd.notna(n) and \
      n >= rules.min_reads_at_site and true > primed


def _explain_failure(row, srow, before, rules, reason):
  """result and reason of a sample with no call on one side"""
  q = read_quality(srow)
  if not before and row.get("no_flucut_median_depth", 99) \
      < rules.low_depth:
    return "no call (low depth)", \
        (f"{ctx.site_spec()['gene']} median depth "
         f"{row.no_flucut_median_depth:.0f}× without flucut; IRMA "
         f"masks the site")
  if _low_quality_partly_removed(row, srow, before, rules):
    T, P = rules.true, rules.primed
    return "artefact masked (low qual)", \
        (f"with flucut {row[f'flucut_fraction_{T}']:.0%} of "
         f"{int(row.flucut_reads_at_codon)} reads at the site are {T}, "
         f"{row[f'flucut_fraction_{P}']:.0%} {P}; median read quality "
         f"Q{q:g}: flucut misses the primer of some artefact reads; "
         f"IRMA masks the site")
  statuses = [row.get(f"{s}_status") for s in ("no_flucut", "flucut")]
  return "failed", reason + "; " + "; ".join(dict.fromkeys(
      s for s in statuses if isinstance(s, str) and s != "ok"))


def outcomes(table, rows, rules):
  """The outcome and its reason for each sample of <table> (rows: the
  dataset row of each sample)."""
  calls = []
  for _, row in table.iterrows():
    srow = rows[row.sample_id]
    before, after = row.get("no_flucut_aa"), row.get("flucut_aa")
    before = before if isinstance(before, str) else ""
    after = after if isinstance(after, str) else ""
    primed_before = row.get(f"no_flucut_fraction_{rules.primed}")
    result, reason = rules.outcome(
        row.role, before, after, _reads_at_site(row, rules, "flucut"),
        None if pd.isna(primed_before) else primed_before)
    if result == "failed":
      result, reason = _explain_failure(row, srow, before, rules, reason)
    calls.append((result, reason))
  return calls


def left_out(table, rows):
  """The samples with a step missing: not yet processed."""
  return {sid for sid in table.sample_id
          if [s for s in missing_steps(rows[sid])
              if s not in ("classifier", "predictions")]}


def remarks(row, rules, thresholds, notes_remarks, source_remarks):
  """Hints at the likely reason of a doubtful result."""
  out = []
  depth = row.get("flucut_depth_at_codon")
  if pd.notna(depth) and depth < rules.min_depth_at_site:
    out.append(f"low depth at the site with flucut ({int(depth)} reads)")
  k = row.get(f"flucut_fraction_{rules.primed}")
  low, high = thresholds["mixed_fraction"]
  if pd.notna(k) and low <= k <= high:
    out.append(f"mixed reads at the site with flucut ({k:.0%} "
               f"{rules.primed})")
  primer = row.get("flucut_primer_fraction")
  if pd.notna(primer) and primer >= thresholds["primer_fraction"]:
    out.append(f"{primer:.0%} of the reads at the site start at the "
               f"internal primer site after flucut")
  median = row.get("flucut_median_depth")
  if pd.notna(median) and median < thresholds["low_median_depth"]:
    out.append(f"low {ctx.site_spec()['gene']} coverage with flucut "
               f"(median {median:.0f})")
  if row.reads_source in source_remarks:
    out.append(source_remarks[row.reads_source])
  out.extend(text for key, text in notes_remarks.items()
             if key in row.notes)
  return "; ".join(out)
