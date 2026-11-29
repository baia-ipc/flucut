"""What flucut chose in each run: scheme, platform, error allowance.

Reads the paths of the JSON summaries of flucut, one per line on the
standard input, each trim/<condition>/seed<N>/<config>/flucut/
flucut_summary.json, and writes a TSV table on the standard output:
condition, seed, config, the influenza A scheme chosen (-s auto) and
how, the platform used and what the first reads looked like (-p auto),
the error allowance (-e auto) and the error rate measured, and the
reference set used (none with -r off).
"""

import json
import os
import sys


def main():
  print("condition\tseed\tconfig\tscheme\tscheme_outcome\tplatform\t"
        "platform_given\treads_look\tmax_errors\tmeasured_error_rate\t"
        "references")
  rows = []
  for path in sys.stdin.read().split():
    parts = path.split("/")
    condition, seed, config = parts[1], parts[2][4:], parts[3]
    with open(path) as f:
      d = json.load(f)
    choice = (d.get("scheme") or {}).get("choice") or {}
    settings = d.get("settings") or {}
    check = settings.get("platform_check") or {}
    errors = settings.get("max_errors") or {}
    refs = (d.get("references") or {}).get("file") or "none"
    rows.append((condition, int(seed), config,
                 choice.get("influenza_a_scheme", d["scheme"]["name"]),
                 choice.get("outcome", "given"),
                 settings.get("platform", "NA"), check.get("given", "NA"),
                 check.get("reads_look", "NA"), errors.get("value", "NA"),
                 errors.get("error_rate", "NA"), os.path.basename(refs)))
  for r in sorted(rows):
    print("\t".join(str(x) for x in r))


if __name__ == "__main__":
  main()
