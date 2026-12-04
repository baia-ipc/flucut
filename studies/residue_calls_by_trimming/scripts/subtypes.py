"""The subtype of each sample from three sources: the sheet, flucut
(read from flucut_summary.json of each sample) and the HA and NA references
IRMA settled on, without and with flucut.

flucut names a subtype by picking, for each segment, the reference its
reads map to best. IRMA does the same with its own reference set, and
names its output files after the chosen one (A_HA_H5.fasta,
A_NA_N1.fasta), so its subtype can be read off the file names.
"""

import glob
import json
import os
import re

import pandas as pd

import study_context as ctx

SUBTYPE = re.compile(r"H\d+N\d+")
STAGES = [("no_flucut", "IRMA without flucut"),
          ("flucut", "IRMA with flucut")]
# the dataset column of the IRMA run of each stage
IRMA_DIRS = {"no_flucut": "irma_untrimmed_dir", "flucut": "irma_dir"}
COMPARISONS = [("flucut", "IRMA with flucut"),
               ("flucut", "sheet"),
               ("IRMA without flucut", "IRMA with flucut"),
               ("sheet", "IRMA with flucut")]


def _segment(irma_dir: str, segment: str) -> str:
  """The H or N number of the references IRMA chose for one segment,
    from the names of its output files."""
  pattern = re.compile(rf"A_{segment}_([HN]\d+)\.fasta$")
  found = {m.group(1) for path in
           glob.glob(os.path.join(irma_dir, f"A_{segment}_*.fasta"))
           for m in [pattern.search(os.path.basename(path))] if m}
  return "/".join(sorted(found))


def irma_subtype(irma_dir) -> str:
  """The subtype of an IRMA run, '' if it has no HA or NA output."""
  if not isinstance(irma_dir, str) or not os.path.isdir(irma_dir):
    return ""
  return _segment(irma_dir, "HA") + _segment(irma_dir, "NA")


def flucut_subtypes(rows: dict) -> pd.DataFrame:
  """The subtype flucut names for each sample, with the version of
    flucut and the reference set, from the sample's flucut_summary.json;
    <rows>: the dataset row of each sample. A sample without the summary
    is left out."""
  out = []
  for sid, row in rows.items():
    try:
      with open(ctx.flucut_summary_path(row)) as handle:
        summary = json.load(handle)
      subtype = summary["all"]["sample"].get("subtype") or ""
    except (OSError, ValueError, KeyError, TypeError):
      continue
    reference_file = (summary.get("references") or {}).get("file") or ""
    out.append({"sample_id": sid, "subtype": subtype,
                "flucut_version": summary.get("version", ""),
                "reference_set": os.path.basename(reference_file)})
  return pd.DataFrame(out, columns=["sample_id", "subtype",
                                    "flucut_version", "reference_set"])


def sheet_subtype(isolates) -> str:
  """The subtype the sheet gives for the isolates of a barcode."""
  if not isinstance(isolates, str):
    return ""
  return "/".join(dict.fromkeys(SUBTYPE.findall(isolates)))


def subtype_table(samples: pd.DataFrame, rows: dict,
                  named: pd.DataFrame) -> pd.DataFrame:
  """One row per sample with the subtype of every source; <rows>: the
  dataset row of each sample, <named>: the subtypes flucut names."""
  out = pd.DataFrame({"run": samples.run, "barcode": samples.barcode,
                      "role": samples.role,
                      "sheet": samples.isolates.map(sheet_subtype),
                      "sample_id": samples.sample_id})
  by_flucut = named.set_index("sample_id").subtype \
      if "subtype" in named else pd.Series(dtype=str)
  out["flucut"] = [by_flucut.get(sid, "") for sid in out.sample_id]
  for label, name in STAGES:
    column = IRMA_DIRS[label]
    out[name] = [irma_subtype(rows[sid][column])
                 for sid in out.sample_id]
  out["flucut agrees with IRMA"] = [
      same(a, b) for a, b in zip(out["flucut"], out["IRMA with flucut"])]
  front = ["run", "barcode", "role", "sheet", "flucut"]
  return out[front + [c for c in out.columns if c not in front
                      and c != "sample_id"] + ["sample_id"]]


def same(a: str, b: str) -> str:
  """'yes', 'no', or '–' when one of the two is missing."""
  if not a or not b:
    return "–"
  return "yes" if a == b else "no"


def agreement_counts(table: pd.DataFrame) -> pd.DataFrame:
  """How often each pair of sources gives the same subtype."""
  rows = []
  for left, right in COMPARISONS:
    verdicts = [same(a, b) for a, b in zip(table[left], table[right])]
    rows.append({"compared": f"{left} vs {right}",
                 "same": verdicts.count("yes"),
                 "different": verdicts.count("no"),
                 "one is missing": verdicts.count("–"),
                 "samples": len(verdicts)})
  return pd.DataFrame(rows)


def disagreements(table: pd.DataFrame) -> pd.DataFrame:
  """The samples where not all three sources agree."""
  cols = ["sheet", "flucut", "IRMA without flucut", "IRMA with flucut"]
  differs = [len({v for v in row if v}) > 1
             for row in table[cols].itertuples(index=False)]
  return table[pd.Series(differs, index=table.index)]
