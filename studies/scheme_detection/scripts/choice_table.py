"""The primer scheme chosen by flucut -s auto in each sample, from its
JSON summary, against the scheme expected.

Usage:
  python3 choice_table.py <samples.tsv> <flucut dir>

<samples.tsv>: sample, platform, protocol, expected scheme (the scheme of
influenza A of the protocol as flucut names it; "untailed" where the
primers carry no tail; "none" where the protocol has no universal primer,
so that no scheme can be chosen; "-" where it is not known),
tab-separated, without a header. The summary of each sample is
<flucut dir>/<sample>/flucut_summary.json.

Output (standard output, sorted by protocol and sample): one row per
sample with the scheme chosen, the outcome, the reads counted and, for
each end, its state, the read ends with the terminus and the two leading
tails with their counts; "correct" is yes or no where the expected scheme
is known ("untailed": correct if the reads are found untailed; "none":
correct if no scheme was chosen for want of termini).
"""

import json
import sys


def end_columns(end):
  tails = sorted(end["tails"].items(), key=lambda kv: (-kv[1], kv[0]))
  termini = end["read_ends_with_terminus"]
  cols = [end["state"], str(termini)]
  for i in range(2):
    if i < len(tails) and tails[i][1] > 0:
      tail, n = tails[i]
      share = "%.4f" % (n / termini) if termini > 0 else "NA"
      cols += [tail, str(n), share]
    else:
      cols += ["-", "0", "0.0000" if termini > 0 else "NA"]
  return cols


def correct(expected, chosen, outcome):
  if expected == "-":
    return "-"
  if expected == "none":
    return "yes" if outcome == "not_found" else "no"
  if expected == "untailed":
    return "yes" if outcome == "untailed" else "no"
  return "yes" if outcome == "chosen" and chosen == expected else "no"


def header():
  cols = ["sample", "platform", "protocol", "expected", "chosen",
          "outcome", "reads", "correct"]
  for e in ("left", "right"):
    cols += [e + "_state", e + "_termini", e + "_tail1", e + "_tail1_n",
             e + "_tail1_share", e + "_tail2", e + "_tail2_n",
             e + "_tail2_share"]
  return cols


def choice_row(sample, platform, protocol, expected, choice):
  chosen = choice["influenza_a_scheme"]
  outcome = choice["outcome"]
  row = [sample, platform, protocol, expected, chosen, outcome,
         str(choice["reads"]), correct(expected, chosen, outcome)]
  for e in ("left", "right"):
    row += end_columns(choice[e])
  return row


def main():
  samples_tsv, flucut_dir = sys.argv[1:3]
  rows = []
  with open(samples_tsv) as f:
    for line in f:
      sample, platform, protocol, expected = \
          line.rstrip("\n").split("\t")
      with open("%s/%s/flucut_summary.json" % (flucut_dir, sample)) as j:
        choice = json.load(j)["scheme"]["choice"]
      rows.append(choice_row(sample, platform, protocol, expected, choice))
  rows.sort(key=lambda r: (r[2], r[0]))
  print("\t".join(header()))
  for r in rows:
    print("\t".join(r))


if __name__ == "__main__":
  main()
