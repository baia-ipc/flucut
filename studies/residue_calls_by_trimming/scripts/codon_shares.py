"""The share of the reads at the site that carry the primer-derived
codon, pooled over groups of samples, without and with flucut, and the
median ratio of the haemagglutinin depth (with / without flucut)."""

import pandas as pd

CODON = "AAA"
CALLED_PRIMER = ("K", "I/K")   # the primer's residue, or the ambiguity


def _num(table, column):
  return pd.to_numeric(table[column], errors="coerce").fillna(0)


def _row(group, table):
  row = {"group": group, "samples": len(table)}
  for arm in ("no_flucut", "flucut"):
    reads = int(_num(table, f"{arm}_reads_at_codon").sum())
    primer = int(_num(table, f"{arm}_{CODON}").sum())
    row[f"{arm}_reads_at_codon"] = reads
    row[f"{arm}_{CODON}"] = primer
    row[f"{arm}_{CODON}_pct"] = round(100 * primer / reads, 2) if reads \
        else ""
  before = pd.to_numeric(table["no_flucut_median_depth"], errors="coerce")
  after = pd.to_numeric(table["flucut_median_depth"], errors="coerce")
  ratio = (after / before).replace([float("inf")], float("nan")).dropna()
  row["median_depth_ratio"] = round(ratio.median(), 3) if len(ratio) else ""
  return row


def codon_shares(table):
  """One row per group: the samples called with the primer's residue
  (or the ambiguity) without flucut, the artefact samples of the sheet,
  those with a call at the site in both arms, and the controls."""
  called = table[table.no_flucut_aa.isin(CALLED_PRIMER)]
  artefact = table[table.role == "artefact"]
  both = artefact[(artefact.no_flucut_status == "ok")
                  & (artefact.flucut_status == "ok")]
  groups = [("called K or I/K without flucut", called),
            ("artefact samples", artefact),
            ("artefact samples, a call in both arms", both),
            ("controls", table[table.role == "control"])]
  return pd.DataFrame([_row(name, t) for name, t in groups])
