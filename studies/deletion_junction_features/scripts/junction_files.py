"""The files the junction scripts share: tables, the per-sample files,
the samples and the isolates they share."""
import os

import numpy as np
import pandas as pd

# gzip without a time stamp, so that two runs give identical files
GZIP = {"method": "gzip", "mtime": 0}
# the distance of a breakpoint to a site when the sample has none
NO_SITE = 10**9


def read_tsv(path: str) -> pd.DataFrame:
  return pd.read_csv(path, sep="\t", keep_default_na=False)


def read_samples(path: str) -> pd.DataFrame:
  """The sample table of junction_samples.py, sorted by sample."""
  return read_tsv(path).astype({"isolate": str}) \
      .sort_values("sample_id").reset_index(drop=True)


def load(directory: str, kind: str, samples: pd.DataFrame) -> pd.DataFrame:
  """The per-sample tables <directory>/<kind>/<sample>.tsv.gz of the
  samples, one after the other, with the column sample_id first."""
  parts = []
  for s in samples["sample_id"]:
    df = read_tsv(os.path.join(directory, kind, s + ".tsv.gz"))
    df.insert(0, "sample_id", s)
    parts.append(df)
  return pd.concat(parts, ignore_index=True)


def isolate_sets(samples: pd.DataFrame) -> list[frozenset]:
  """The isolates of each sample (column isolate: comma-separated)."""
  return [frozenset(filter(None, str(x).split(",")))
          for x in samples["isolate"]]


def same_isolate(a: frozenset, b: frozenset) -> bool:
  """Two libraries are of the same isolate if they share one."""
  return bool(a & b)


def sharing_an_isolate(samples: pd.DataFrame) -> set[str]:
  """The samples that share an isolate with another sample."""
  isos = isolate_sets(samples)
  names = list(samples["sample_id"])
  return {names[i] for i in range(len(names))
          if any(k != i and same_isolate(isos[i], isos[k])
                 for k in range(len(names)))}


def nearest(df: pd.DataFrame, a: str, b: str) -> pd.Series:
  """The smaller of two distances to a site, NO_SITE where neither
  breakpoint has a site (-1)."""
  x = df[a].replace(-1, NO_SITE)
  y = df[b].replace(-1, NO_SITE)
  return np.minimum(x, y)
