"""Which reads each IRMA run assembled, by what the mapping says they
are (the per-read table of amplicon-classifier)."""

from collections import Counter

from amplicon_classifier.table import read_table

from .irma import IrmaRun


def count_usage(reads_table: str, genes: dict[str, str],
                runs: list[IrmaRun]) -> Counter:
    """For each run, the reads of each class assembled or not
    ("irma", label, class, assembled), and of the reads assembled which
    map, those IRMA assigned to a segment they map to ("irma_segment",
    label, same). `genes`: the gene of each reference."""
    counts: Counter = Counter()
    for read in read_table(reads_table):
        truth = read.truth
        mapped = {genes[u.reference] for u in read.units}
        for run in runs:
            segment = run.used.get(read.name)
            counts["irma", run.label, truth, segment is not None] += 1
            if segment is not None and mapped:
                counts["irma_segment", run.label, segment in mapped] += 1
    return counts
