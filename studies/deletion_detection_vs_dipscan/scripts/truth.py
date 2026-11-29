"""The simulated deletion of a sample, and matching junctions to it."""

from dataclasses import dataclass

import pandas as pd

# a junction is taken as the simulated one if both its ends lie within
# this many bases of it: DIPScan merges junctions shifted by up to 15
# bases, and the positions known on the consensus of a sample are
# shifted by up to 10 bases on the reference
TOLERANCE = 20


@dataclass
class Deletion:
  segment: str
  first: int
  last: int
  length: int
  substitutions: int
  coordinates: str

  @property
  def positions(self) -> str:
    return f"{self.first}-{self.last}"

  def matches(self, segment: str, positions: str) -> bool:
    """Whether a junction "first-last" on <segment> is this one."""
    if segment != self.segment or not positions:
      return False
    first, last = (int(x) for x in positions.split("-"))
    return (abs(first - self.first) <= TOLERANCE
        and abs(last - self.last) <= TOLERANCE)


def deletion_of(path: str, genome: str) -> Deletion | None:
  table = pd.read_csv(path, sep="\t", comment="#", dtype=str)
  rows = table[table["genome"] == genome]
  if rows.empty:
    return None
  row = rows.iloc[0]
  first, last = (int(x) for x in row["positions"].split("-"))
  return Deletion(row["segment"], first, last, int(row["deletion_length"]),
          int(row["substitutions"]), row["coordinates"])


def sample_row(path: str, sample: str) -> pd.Series:
  """The row of a sample in the samples table."""
  table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
  rows = table[table["sample"] == sample]
  if rows.empty:
    raise SystemExit(f"not in {path}: {sample}")
  return rows.iloc[0]
