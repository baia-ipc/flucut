"""What flucut reports about the subtypes of a sample.

From the JSON summary (flucut_summary.json), for the HA and the NA:
the leading and the second subtype among the reads with several voting
probes, the reads of each, those of the second subtype expected by
chance, the excess and its share, whether it is above the threshold of
the remark, and the reads whose probes vote for several subtypes at
once (scattered reads) with the remark of a distant reference. A build
which does not write a value leaves it empty.

From the messages (-D), for each segment and reference: the votes of
the probes and the agreement of the probes within a read (the reads
whose voting probes all vote for that reference, and those expected if
the probes voted independently of their read).
"""

import re

from Bio import SeqIO

GENES = ["HA", "NA"]
SUBTYPE_COLUMNS = ["leading", "second", "reads", "leading_reads",
                   "leading_share", "second_reads", "second_expected",
                   "second_excess", "second_share", "above_threshold",
                   "scattered_reads", "scattered_share",
                   "distant_reference"]
FLAGS = {"above_threshold", "distant_reference"}

VOTES = re.compile(r"votes of segment (\d) .*: (\S+) (\d+)$")
AGREEMENT = re.compile(
    r"probes within a read of segment (\d) .*: (\d+) reads with several "
    r"voting probes, all for one reference in (\d+) .*expected: (.*)$")
BY_REFERENCE = re.compile(r"(\S+) (\d+) \(([0-9.]+)\)")


def sample_section(summary):
  """The section of the whole input: `all`, or the first group."""
  if summary.get("all"):
    return summary["all"]
  return summary["groups"][0]


def value(entry, key):
  if key == "leading_share":
    return "%.4f" % (entry["leading_reads"] / max(1, entry["reads"]))
  if key not in entry:
    return ""
  v = entry[key]
  if key in FLAGS:
    return str(int(v))
  if v is None:
    return "none"
  return str(v)


def subtype_rows(summary):
  """[reads in, subtype named, gene, SUBTYPE_COLUMNS...] for the HA
  and the NA; the counts empty where flucut counted none."""
  section = sample_section(summary)
  info = section["sample"]
  counts = info.get("subtype_reads") or {}
  rows = []
  for gene in GENES:
    entry = counts.get(gene.lower())
    head = [str(section["reads"]["in"]), info.get("subtype") or "none",
            gene]
    if not entry:
      rows.append(head + [""] * len(SUBTYPE_COLUMNS))
    else:
      rows.append(head + [value(entry, k) for k in SUBTYPE_COLUMNS])
  return rows


def agreement(messages):
  """By segment number: reads (with several voting probes), votes,
  agreeing and expected (each by reference)."""
  segments = {}

  def entry(s):
    return segments.setdefault(int(s), {"reads": 0, "votes": {},
                                        "agreeing": {}, "expected": {}})

  for line in messages.splitlines():
    m = VOTES.search(line)
    if m:
      entry(m.group(1))["votes"][m.group(2)] = int(m.group(3))
      continue
    m = AGREEMENT.search(line)
    if m:
      e = entry(m.group(1))
      e["reads"] = int(m.group(2))
      for ref, observed, expected in BY_REFERENCE.findall(m.group(4)):
        e["agreeing"][ref] = int(observed)
        e["expected"][ref] = float(expected)
  return segments


def agreement_rows(messages, subtypes):
  """[segment, reads, reference, subtype, votes, segment votes,
  agreeing, expected] for each segment and reference with votes;
  <subtypes>: the subtype of each reference, by name."""
  rows = []
  for segment, e in sorted(agreement(messages).items()):
    total = sum(e["votes"].values())
    for ref, votes in e["votes"].items():
      rows.append([str(segment), str(e["reads"]), ref,
                   subtypes.get(ref, "unknown"), str(votes), str(total),
                   str(e["agreeing"].get(ref, 0)),
                   "%.1f" % e["expected"].get(ref, 0)])
  return rows


# the subtype in a FASTA description: the first H<n>N<n> anywhere in it,
# as flucut reads it (src/seq/references/reference-subtype.c)
SUBTYPE = re.compile(r"H\d+N\d+")
USED_REFERENCES = re.compile(r"\d+ reference sequences read from (\S+)")


def reference_subtypes(path):
  """The subtype in the description of each record, by name."""
  subtypes = {}
  for record in SeqIO.parse(path, "fasta"):
    name, title = record.id, record.description
    m = SUBTYPE.search(title)
    subtypes[name] = m.group(0) if m else "unknown"
  return subtypes


def references_used(messages):
  """The reference file flucut read, from its messages (None if not
  said)."""
  m = USED_REFERENCES.search(messages)
  return m.group(1) if m else None
