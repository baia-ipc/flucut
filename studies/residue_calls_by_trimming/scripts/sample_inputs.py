"""The per-sample inputs of the collection: the table of the samples,
the call at the site of every IRMA run, and the read classes of flucut."""

import json
import os

import pandas as pd
from predictions_eval.flucut_names import WRITTEN_BY_ORIGIN, present_name

import study_context as ctx

# flucut's categories of written reads, in the order of its reports
CATEGORIES = ["full", "internal_5p", "internal_3p", "deletion", "fragment",
              "unplaced_amplicon", "unplaced_fragment"]

LABELS = ["no_flucut", "flucut"]
SITE_FIELDS = ["aa", "codon", "motif", "status", "origin",
               "primer_fraction", "fraction_{primed}", "fraction_{true}",
               "reads_at_codon", "{primed_codon}", "{true_codon}",
               "other", "depth_at_codon", "median_depth"]


def read_manifest(path):
  return pd.read_csv(path, sep="\t", dtype=str,
                     keep_default_na=False)


def join(values):
  return "; ".join(dict.fromkeys(v for v in values if v))


def sample_table(manifest, samples):
  """One row per sample of the dataset (<samples>: its rows, by sample)
  with the isolates, the notes and the baseline of the sheet's
  manifest, and the columns the dataset gives."""
  m = manifest[manifest.sample_id.isin(samples)
             & (manifest.selected == "yes")]
  grouped = m.groupby("sample_id", sort=False)
  out = grouped.agg(isolates=("isolate", join), host=("host", join),
                    in_old_analysis=("in_old_analysis", "first"),
                    baseline=("baseline_irma_path", "first"),
                    notes=("notes", join)).reset_index()
  out["baseline_reused"] = ["yes" if b else "no" for b in out.baseline]
  s = out.sample_id.map(samples)
  out["run"] = [r["run"] for r in s]
  out["barcode"] = [r["barcode"] for r in s]
  out["reads_source"] = [r["reads_source"] for r in s]
  out["reads_path"] = [r["reads_1"] for r in s]
  out["selection"] = [r["selection"] for r in s]
  out["role"] = [r["role"] for r in s]
  out["host"] = [r["host"] for r in s]
  columns = ["sample_id", "run", "barcode", "isolates", "host",
             "reads_source", "reads_path", "in_old_analysis",
             "baseline_reused", "selection", "notes", "role"]
  return out[columns].sort_values("sample_id", ignore_index=True)


def site_fields(rules):
  return [f.format(true=rules.true, primed=rules.primed,
                   true_codon=rules.codons[0],
                   primed_codon=rules.codons[1]) for f in SITE_FIELDS]


def collect_site(samples, rows, rules):
  """Long table of every IRMA run at the site, and its wide form."""
  frames = []
  for sid in samples.sample_id:
    path = ctx.site_table_path(rows[sid])
    if os.path.exists(path):
      frames.append(pd.read_csv(path, sep="\t"))
  fields = site_fields(rules)
  long = pd.concat(frames, ignore_index=True) if frames else \
      pd.DataFrame(columns=["sample_id", "label"] + fields)
  wide = samples[["sample_id"]].copy()
  for label in LABELS:
    part = long[long.label == label].set_index("sample_id")
    for field in fields:
      if field in part:
        wide[f"{label}_{field}"] = wide.sample_id.map(part[field])
  return long, wide


def read_quality(row):
  """Median quality of the reads given to flucut."""
  try:
    with open(ctx.flucut_summary_path(row)) as handle:
      return json.load(handle)["all"]["read_quality"]["input"]["median"]
  except (OSError, ValueError, KeyError, TypeError):
    return None


def read_classes(samples, rows):
  """The reads flucut wrote, by class: full, internal (primed at either
  end), deletion and all others."""
  out = []
  for sid in samples.sample_id:
    path = ctx.flucut_summary_path(rows[sid])
    if not os.path.exists(path):
      continue
    with open(path) as handle:
      data = json.load(handle)["all"]
    written = {present_name(k): v
               for k, v in data.get("written_by_category", {}).items()}
    named = {"full": "full", "internal": "int", "deletion": "del"}
    taken = {c for k in named.values() for c in WRITTEN_BY_ORIGIN[k]}
    classes = {k: sum(written.get(c, 0) for c in WRITTEN_BY_ORIGIN[o])
               for k, o in named.items()}
    classes["other"] = sum(v for k, v in written.items()
                           if k not in taken)
    # and each of flucut's categories on its own
    classes.update({f"cat_{c}": written.get(c, 0) for c in CATEGORIES})
    out.append({"sample_id": sid, "reads_in": data["reads"]["in"],
                "reads_written": data["reads"]["written"], **classes,
                "subtype": data.get("sample", {}).get("subtype", "")})
  return pd.DataFrame(out)
