"""
The places of a site relative to the terminus, as the table of listed
sites names them.

The table results/sites/listed_sites.tsv of read_classification_vs_mapping
gives each site a `place`: near the terminus (within the terminal window)
or far from it. The window and the two labels are defined there
(site_distribution.py) and taken from there, so that a change of the
window changes the selection here and the names of the output items.
"""

import os
import sys

import pandas as pd

_CLASSIFICATION = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "..", "..", "read_classification_vs_mapping",
                               "scripts")
if _CLASSIFICATION not in sys.path:
  sys.path.append(_CLASSIFICATION)

from site_distribution import FAR_LABEL, NEAR, NEAR_LABEL  # noqa: E402

WINDOW_BASES = NEAR
FAR_ITEM = f"beyond_{NEAR}_bases"      # as part of the name of an output item


class EmptySelection(ValueError):
  """A selection that must hold something is empty."""


def require_rows(table: pd.DataFrame, what: str, hint: str = "") -> None:
  """Stop with a clear message when <table> has no rows."""
  if len(table) == 0:
    raise EmptySelection(f"no {what}" + (f": {hint}" if hint else ""))


def require_far_sites(sites: pd.DataFrame) -> pd.DataFrame:
  """The sites labelled far from the terminus; fails when there are
  none, naming the labels the table has."""
  far = sites[sites["place"] == FAR_LABEL]
  found = sorted(sites["place"].unique())
  require_rows(far, f"3' sites labelled '{FAR_LABEL}'",
               f"the table's place labels are {found}")
  return far
