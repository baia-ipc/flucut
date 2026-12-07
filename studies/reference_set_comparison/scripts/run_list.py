"""The flucut call of each sample: the read files and the options for
its platform.

Usage:
  python3 run_list.py <settings.yaml> < samples.tsv

samples.tsv (no header, tab-separated): sample, reads_1, reads_2,
flucut_options, platform; a column may be empty. The options are the
sample's own `flucut_options` if it has some; otherwise those that
settings.yaml gives for its platform (`platform_options`), the platform
being the sample's or `platform_default`. This lets a sample sheet without
flucut_options be run.

Output (standard output): sample, reads_1, reads_2, options, with "-" for
an empty value.
"""

import sys

import yaml


def dash(value):
  return value if value not in ("", None) else "-"


def options_of(row, settings):
  sample, reads_1, reads_2, own, platform = row
  if own not in ("", "-"):
    return own
  platform = platform or settings.get("platform_default", "nanopore")
  return (settings.get("platform_options") or {}).get(platform) or ""


def run_list(rows, settings):
  """[sample, reads_1, reads_2, options] for each row, "-" for empty"""
  return [[dash(r[0]), dash(r[1]), dash(r[2]), dash(options_of(r, settings))]
          for r in rows]


def read_rows(lines):
  rows = []
  for line in lines:
    f = line.rstrip("\n").split("\t")
    rows.append((f + [""] * 5)[:5])
  return rows


if __name__ == "__main__":
  with open(sys.argv[1]) as handle:
    config = yaml.safe_load(handle) or {}
  for r in run_list(read_rows(sys.stdin), config):
    print("\t".join(r))
