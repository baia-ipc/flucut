#!/usr/bin/env python3
"""Scan the fusion-peptide anchor for uniqueness over panels of
haemagglutinin records.

flucut finds the cleavage site beside the fusion peptide that starts HA2:
it looks for the peptide pattern in a reference, takes the bases from its
first codon as an anchor, and searches that anchor in each read. Two
things have to hold for the anchor to find the right place:

  the peptide occurs exactly once in the reference, so that the anchor is
  built where it should be; and

  the bases of the anchor are found nowhere else in the reference within
  the errors a read is searched with, so that a read whose own site
  carries an error is not matched somewhere else instead.

flucut checks both when it builds its anchors and reports what it finds
at --debug. This step runs it over each panel and turns those lines into
a table, so that the anchor is measured against the records of the panels
and not only against the references flucut ships.

The reads given to flucut are its own test reads: the anchors are built
from the references before any read is touched, so nothing is measured on
them.

Usage:
    anchor_scan.py <panels.tsv> <results dir> <work dir> <logs dir>
                   <reads>
"""

import os
import re
import shutil
import subprocess
import sys

from studylib.tables import write_tsv

SEVERAL = re.compile(r"The fusion peptide occurs (\d+) times in the HA "
                     r"reference (\S+?):")
# every HA reference which gives no site says which of the reasons it is
NO_SITE = re.compile(r"The cleavage site is not read from the HA "
                     r"reference (\S+?): (.+?)\s*$")
ELSEWHERE = re.compile(r"The bases of the fusion peptide anchor are "
                       r"found elsewhere in the HA reference (\S+) as "
                       r"well")
WITH_PEPTIDE = re.compile(r"\((\d+) HA references with the fusion "
                          r"peptide\)")
NO_PEPTIDE = "the fusion peptide is not in it"
REASONS = {"no_fusion_peptide": NO_PEPTIDE,
           "anchor_past_the_end": "the anchor reaches past its end",
           "site_before_the_start": "the site would lie before its start"}


def records_of(panel: str) -> list[str]:
  """The accessions of a FASTA, in the order they appear."""
  names = []
  with open(panel) as f:
    for line in f:
      if line.startswith(">"):
        names.append(line[1:].split()[0])
  return names


def scan(panel: str, binary: str, reads: str, work: str,
         log_path: str) -> tuple:
  """Run flucut over one panel and read its report of the anchors."""
  done = subprocess.run(
      [binary, "-D", "-r", panel, "-o", work, reads],
      capture_output=True, text=True, check=False)
  log = done.stdout + done.stderr
  # the log is the record of the scan and is kept; what flucut wrote from
  # the test reads is not, and goes away with the directory
  os.makedirs(os.path.dirname(log_path), exist_ok=True)
  with open(log_path, "w") as f:
    f.write(log)
  shutil.rmtree(work, ignore_errors=True)
  if done.returncode != 0:
    sys.exit(f"flucut failed on {panel}:\n{log[-2000:]}")

  occurrences, no_site, elsewhere = {}, {}, set()
  with_peptide = None
  for line in log.splitlines():
    found = SEVERAL.search(line)
    if found:
      occurrences[found.group(2)] = int(found.group(1))
    found = NO_SITE.search(line)
    if found:
      no_site[found.group(1)] = found.group(2)
    found = ELSEWHERE.search(line)
    if found:
      elsewhere.add(found.group(1))
    found = WITH_PEPTIDE.search(line)
    if found:
      with_peptide = int(found.group(1))
  return occurrences, no_site, elsewhere, with_peptide


def summary_row(name, names, occurrences, no_site, elsewhere,
                with_peptide) -> dict:
  # flucut's own summary line is the authority for how many references it
  # built an anchor from; counting the records of the file would count
  # records it never looked at. A record whose description names neither
  # a segment nor the gene is not read as a haemagglutinin at all, and
  # nothing is said about it, so the two numbers are reported side by
  # side and their difference with them.
  several = {n for n, c in occurrences.items() if c > 1} - set(no_site)
  reasons = {}
  for why in no_site.values():
    reasons[why] = reasons.get(why, 0) + 1
  row = {"panel": name, "records": len(names),
         "anchor_built": with_peptide,
         "anchor_once": with_peptide - len(several),
         "anchor_several_times": len(several),
         "no_site": len(no_site)}
  for column, why in REASONS.items():
    row[column] = reasons.get(why, 0)
  row["bases_found_elsewhere"] = len(elsewhere)
  # a record flucut did not read as a haemagglutinin at all: every one it
  # did read either gives a site or says why not
  row["not_read_as_ha"] = len(names) - with_peptide - len(no_site)
  return row


def main() -> None:
  panels_tsv, results, work, logs, reads = sys.argv[1:6]
  binary = os.environ["FLUCUT"]
  if not os.path.exists(reads):
    sys.exit(f"{reads} is missing: the scan needs flucut's test reads")
  panels = []
  with open(panels_tsv) as f:
    for line in f:
      name, path = line.rstrip("\n").split("\t")
      panels.append((name, path))

  summary, per_record = [], []
  for name, path in panels:
    names = records_of(path)
    occurrences, no_site, elsewhere, with_peptide = scan(
        path, binary, reads, os.path.join(work, name),
        os.path.join(logs, name + ".log"))
    if with_peptide is None:
      print(f"{name}: flucut said nothing about the cleavage site; the "
            f"descriptions of the panel name no segment and no gene")
      with_peptide = 0
    summary.append(summary_row(name, names, occurrences, no_site,
                               elsewhere, with_peptide))
    several = {n for n, c in occurrences.items() if c > 1} - set(no_site)
    for record in sorted(several | set(no_site) | elsewhere):
      per_record.append({
          "panel": name, "record": record,
          "peptide_occurrences": occurrences.get(
              record, 0 if no_site.get(record) == NO_PEPTIDE else 1),
          "anchor": ("not built" if record in no_site else
                     "several times" if record in several else "once"),
          "why_no_site": no_site.get(record, ""),
          "bases_found_elsewhere": record in elsewhere})
    print(f"{name}: {len(names)} records, anchor built from "
          f"{with_peptide} ({with_peptide - len(several)} with the "
          f"peptide once, {len(several)} with it several times), "
          f"{len(no_site)} with no site, {len(elsewhere)} whose anchor "
          f"bases occur elsewhere")

  summary.sort(key=lambda r: r["panel"])
  per_record.sort(key=lambda r: (r["panel"], r["record"]))
  write_tsv(os.path.join(results, "anchors.tsv"), summary)
  write_tsv(os.path.join(results, "anchor_records.tsv"), per_record)


if __name__ == "__main__":
  main()
