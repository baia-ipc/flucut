"""Reading FASTQ files and looking for the conserved segment termini."""

import gzip
from collections.abc import Iterator

# the conserved termini of the influenza A segments (the Uni12 and Uni13
# primers without tail), and their reverse complements
TERMINI = {
  "uni12": ("AGCAAAAGCAGG", "AGCGAAAGCAGG"),
  "uni12_rc": ("CCTGCTTTTGCT", "CCTGCTTTCGCT"),
  "uni13": ("AGTAGAAACAAGG",),
  "uni13_rc": ("CCTTGTTTCTACT",),
}
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq: str) -> str:
  return seq.translate(_COMPLEMENT)[::-1]


def read_fastq(path: str) -> Iterator[tuple[str, str]]:
  """Yield (title without @, sequence) of each record."""
  opener = gzip.open if path.endswith(".gz") else open
  with opener(path, "rt") as handle:
    while True:
      title = handle.readline().rstrip("\n")
      if not title:
        return
      seq = handle.readline().rstrip("\n")
      handle.readline()
      handle.readline()
      yield title[1:], seq


def describe(path: str, start_window: int = 25) -> dict[str, int | float]:
  """Counts of a read file: reads, lengths, and reads which contain a
    conserved terminus exactly, anywhere or within <start_window> bases
    of the read start."""
  counts: dict[str, int | float] = {"reads": 0, "bases": 0, "max_length": 0}
  for name in TERMINI:
    counts[f"{name}_anywhere"] = 0
    counts[f"{name}_at_start"] = 0
  for _, seq in read_fastq(path):
    counts["reads"] += 1
    counts["bases"] += len(seq)
    counts["max_length"] = max(counts["max_length"], len(seq))
    for name, patterns in TERMINI.items():
      found = [seq.find(p) for p in patterns]
      found = [f for f in found if f >= 0]
      if found:
        counts[f"{name}_anywhere"] += 1
        if min(found) + len(patterns[0]) <= start_window:
          counts[f"{name}_at_start"] += 1
  counts["mean_length"] = round(counts.pop("bases")
                                / max(counts["reads"], 1), 1)
  return counts


def fasta_lengths(path: str) -> dict[str, int]:
  """The length of each sequence of a FASTA file, by its name."""
  lengths: dict[str, int] = {}
  with open(path) as handle:
    for line in handle:
      if line.startswith(">"):
        name = line[1:].split()[0]
        lengths[name] = 0
      else:
        lengths[name] += len(line.strip())
  return lengths
