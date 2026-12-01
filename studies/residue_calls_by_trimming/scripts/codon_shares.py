"""The share of the reads at the site that carry the residue the primer
writes, pooled over groups of samples, without and with flucut, and the
median ratio of the haemagglutinin depth (with / without flucut)."""

import pandas as pd

import study_context as ctx


def _num(table, column):
  return pd.to_numeric(table.get(column), errors="coerce").fillna(0)


def _row(group, table, primed):
  row = {"group": group, "samples": len(table)}
  for arm in ("no_flucut", "flucut"):
    reads = _num(table, f"{arm}_reads_at_codon")
    primer = (reads * _num(table, f"{arm}_fraction_{primed}")).sum()
    total = int(reads.sum())
    row[f"{arm}_reads_at_codon"] = total
    row[f"{arm}_reads_{primed}"] = int(round(primer))
    row[f"{arm}_{primed}_pct"] = round(100 * primer / total, 2) if total \
        else ""
  before = _num(table, "no_flucut_median_depth").replace(0, float("nan"))
  after = _num(table, "flucut_median_depth")
  ratio = (after / before).replace([float("inf")], float("nan")).dropna()
  row["median_depth_ratio"] = round(ratio.median(), 3) if len(ratio) else ""
  return row


def called_at_site(column):
  """Where the arm made a call at the site: the residue is given."""
  return column.notna() & (column.astype(str) != "")


def codon_shares(table):
  """One row per group: the samples called with the primer's residue
  (or the ambiguity) without flucut, the artefact samples of the sheet,
  those with a call at the site in both arms, and the controls."""
  true, primed = ctx.residues()
  called_primer = (primed, f"{true}/{primed}")
  called = table[table.no_flucut_aa.isin(called_primer)]
  artefact = table[table.role == "artefact"]
  both = artefact[called_at_site(artefact.no_flucut_aa)
                  & called_at_site(artefact.flucut_aa)]
  groups = [(f"called {primed} or {true}/{primed} without flucut", called),
            ("artefact samples", artefact),
            ("artefact samples, a call in both arms", both),
            ("controls", table[table.role == "control"])]
  return pd.DataFrame([_row(name, t, primed) for name, t in groups])
