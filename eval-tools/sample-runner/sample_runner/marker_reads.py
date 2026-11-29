"""The residues each read carries at a marker, from the alignments of an
IRMA run.

A consensus gives one call per marker; the reads give a distribution,
which is what flucut itself reports for its markers. Here the
distribution is read from the BAMs IRMA wrote for the runs without and
with flucut (nothing is mapped again): every primary alignment covering
the whole window of a residue marker, without a deletion in it, is
translated, and the reads are counted by the residues they carry.
"""

import collections

import pysam
from Bio.Seq import Seq


def window_values(bam_path: str, contig: str, start: int,
                  end: int) -> collections.Counter:
    """Reads by the residues they carry over the 0-based window
    [start, end) (whole codons)."""
    bases = collections.defaultdict(dict)
    with pysam.AlignmentFile(bam_path) as bam:
        for col in bam.pileup(contig, start, end, truncate=True,
                              stepper="nofilter", max_depth=10 ** 8,
                              min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary:
                    continue
                key = (a.query_name, a.reference_start)
                bases[key][col.reference_pos] = "-" if pr.is_del else \
                    a.query_sequence[pr.query_position].upper()
    out = collections.Counter()
    width = end - start
    for got in bases.values():
        if len(got) != width:
            continue
        nt = "".join(got[p] for p in range(start, end))
        if "-" in nt or not set(nt) <= set("ACGT"):
            continue
        out[str(Seq(nt).translate())] += 1
    return out


def summary(counts: collections.Counter, attention: str) -> dict:
    """Reads, the values with their counts (most frequent first) and the
    share of reads carrying a residue worth a look (attention: one
    letter per residue of the window, '.' where not watched)."""
    total = sum(counts.values())
    watched = 0
    for value, n in counts.items():
        if any(w != "." and w == v for w, v in zip(attention or "", value)):
            watched += n
    return {"reads": total,
            "values": " ".join(f"{v}:{n}" for v, n in counts.most_common(6)),
            "share_attention": round(watched / total, 4) if total and
            attention else ""}
