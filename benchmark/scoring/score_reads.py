# (c) 2026 Giorgio Gonnella
"""Score the trimmed reads of a tool against the truth of a simulation.

Each output read is found by its name (the first word of its title) in
the simulated reads, and located in its input read (an exact substring,
on either strand: the tools cut, they do not change the bases). The
origin of each base of the input read (truth.tsv.gz of
benchmark/simulation/simulate.py) then tells what was kept and what was removed:

  reads_in, reads_out   reads simulated, reads written
  reads_lost            reads with template bases which were not written
  template_lost         the template bases of these reads
  template_removed      template bases of the written reads removed: in
                        none of the pieces written of the read
  primer_kept           primer bases kept (tail and terminus, at the
                        segment ends), flank_kept: flanking bases kept
  tail_kept, terminus_kept
                        the primer bases kept, apart: those of the tail
                        of a primer, and those of the conserved terminus
                        of the segment (which flucut keeps on purpose at
                        the terminal ends when it has references)
  internal_kept         primer bases kept at the internal priming site
                        (the bases which carry the artefact)
  not_found             written reads not found in their input read
  pieces                written reads which are pieces of a read split
                        by the tool (named <read>_<n>, e.g. Porechop;
                        chimera-segment-<n>-<read>, fastplong; flucut
                        writes a read with an internal deletion as its
                        two flanks, <read>_j1 and <read>_j2)
  split_wrongly         reads written in more pieces than they have
                        amplicons (2 in a read of joined amplicons,
                        simulate.py --joined-share; otherwise 1)
  not_split             reads of joined amplicons written in one piece

Usage:
  python3 -I benchmark/scoring/score_reads.py <simulation dir> <trimmed reads>
      <label> [--no-header]
  python3 -I benchmark/scoring/score_reads.py --columns
Output: a TSV line on the standard output (with a header); --columns
prints the header without the label.
"""

import gzip
import re
import sys

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
  return seq.translate(COMPLEMENT)[::-1]


def open_text(path):
  return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fastq(path):
  """(name, sequence) of each record of a FASTQ file"""
  with open_text(path) as f:
    while True:
      title = f.readline()
      if not title:
        return
      seq = f.readline().strip()
      f.readline()
      f.readline()
      yield title[1:].split()[0], seq


COLUMNS = ["reads_in", "reads_out", "reads_lost", "template_removed",
           "primer_kept", "flank_kept", "internal_kept", "not_found",
           "pieces", "split_wrongly", "not_split", "tail_kept",
           "terminus_kept", "template_lost"]


def main():
  if sys.argv[1:] == ["--columns"]:
    print("\t".join(COLUMNS))
    return
  args = [a for a in sys.argv[1:] if a != "--no-header"]
  if len(args) != 3:
    sys.exit(__doc__)
  simdir, trimmed, label = args
  truth = {}
  with gzip.open(simdir + "/truth.tsv.gz", "rt") as f:
    f.readline()
    for line in f:
      fields = line.rstrip("\n").split("\t")
      amplicons = int(fields[6]) if len(fields) > 6 else 1
      truth[fields[0]] = (fields[4], amplicons)
  inputs = dict(read_fastq(simdir + "/reads.fastq.gz"))
  c = dict.fromkeys(COLUMNS, 0)
  c["reads_in"] = len(truth)
  # the parts kept of each read, as (start, end) in the input read
  kept_parts = {}
  for name, seq in read_fastq(trimmed):
    c["reads_out"] += 1
    if name not in inputs:
      m = re.match(r"(?:chimera-segment-\d+-)?(.*?)(?:_\d+)?(?:_j\d+)?$",
                   name)
      if m is None or m.group(1) not in inputs:
        sys.exit("%s: read not in the simulation" % name)
      name = m.group(1)
      c["pieces"] += 1
    parts = kept_parts.setdefault(name, [])
    read = inputs[name]
    start = read.find(seq)
    if start < 0:
      start = read.find(revcomp(seq))
    if start < 0:
      c["not_found"] += 1
      continue
    parts.append((start, start + len(seq)))
  for name, (labels, amplicons) in truth.items():
    if name not in kept_parts:
      c["reads_lost"] += "T" in labels
      c["template_lost"] += labels.count("T")
      continue
    parts = kept_parts[name]
    # a base is removed if no written part of the read holds it
    removed = list(labels)
    for start, end in parts:
      kept = labels[start:end]
      removed[start:end] = "-" * (end - start)
      c["tail_kept"] += kept.count("t")
      c["terminus_kept"] += kept.count("p")
      c["flank_kept"] += kept.count("f")
      c["internal_kept"] += kept.count("i")
    c["template_removed"] += removed.count("T")
    c["split_wrongly"] += len(parts) > amplicons
    c["not_split"] += 0 < len(parts) < amplicons
  c["primer_kept"] = c["tail_kept"] + c["terminus_kept"]
  if "--no-header" not in sys.argv:
    print("\t".join(["label"] + COLUMNS))
  print("\t".join([label] + [str(c[k]) for k in COLUMNS]))


if __name__ == "__main__":
  main()
