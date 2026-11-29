"""Reading FASTQ files and looking for the conserved segment termini."""

from studylib.sequences import fastq_pairs

# the conserved termini of the influenza A segments (the Uni12 and Uni13
# primers without tail), and their reverse complements
TERMINI = {
  "uni12": ("AGCAAAAGCAGG", "AGCGAAAGCAGG"),
  "uni12_rc": ("CCTGCTTTTGCT", "CCTGCTTTCGCT"),
  "uni13": ("AGTAGAAACAAGG",),
  "uni13_rc": ("CCTTGTTTCTACT",),
}


def describe(path: str, start_window: int = 25) -> dict[str, int | float]:
  """Counts of a read file: reads, lengths, and reads which contain a
    conserved terminus exactly, anywhere or within <start_window> bases
    of the read start."""
  counts: dict[str, int | float] = {"reads": 0, "bases": 0, "max_length": 0}
  for name in TERMINI:
    counts[f"{name}_anywhere"] = 0
    counts[f"{name}_at_start"] = 0
  for _, seq in fastq_pairs(path):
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
