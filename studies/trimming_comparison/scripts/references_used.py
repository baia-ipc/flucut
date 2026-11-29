"""The reference file a run of flucut used, from its JSON summary.

flucut downloads its built-in references to a cache whose name depends on
the types of influenza asked for (--virus), so another arm can be given
the same references only by reading which file a run used.

Usage:
  python3 references_used.py <output directory of flucut>

Output: the path of the reference file (standard output).
"""

import json
import sys


def references_used(summary):
  """the reference file of a flucut summary (a dict), or None"""
  references = summary.get("references") or {}
  return references.get("file") or None


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  with open(sys.argv[1] + "/flucut_summary.json") as f:
    path = references_used(json.load(f))
  if path is None:
    sys.exit(f"{sys.argv[1]}: the run used no references")
  print(path)


if __name__ == "__main__":
  main()
