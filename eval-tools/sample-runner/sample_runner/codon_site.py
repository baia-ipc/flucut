"""One codon of one gene in an IRMA run: its call and the reads at it.

The codon is that of a residue of a reference protein (Met = 1), with an
optional motif of residues around it. It is located by aligning the
gene's consensus of IRMA to the coding sequence of the reference
(cds_alignment.py), so insertions and deletions before it do not shift
it.

Where a primer also anneals inside the gene just before the codon, the
reads primed there carry the primer's bases in the codon and their
alignment starts just before it: the reads starting at most
`primer_window` bases before the codon are counted apart, with those of
them carrying `primed_codon`.
"""

import glob
import os
from dataclasses import dataclass, field

import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq

from sample_runner.cds_alignment import call_amino_acid, map_positions

SEGMENTS = {"PB2": 1, "PB1": 2, "PA": 3, "HA": 4, "NP": 5, "NA": 6,
            "M": 7, "NS": 8}


@dataclass
class SiteSpec:
    """What to read: the reference record, the gene, the residue."""
    reference: str              # FASTA holding the reference record
    record: str                 # its name
    gene: str                   # IRMA's gene name (HA, NA, ...)
    residue: int                # 1-based, Met = 1
    motif: tuple[int, int] | None = None   # residues read around it
    codons: list[str] = field(default_factory=list)  # counted apart
    primed_codon: str = ""      # the codon a primer writes there
    primer_window: int = 8
    contig: str = ""            # the IRMA contig taken first, if several
    virus: str = "A"

    @property
    def table_name(self) -> str:
        return f"{self.gene.lower()}_site.tsv"


@dataclass
class Site:
    codon_start: int | None     # 0-based in the consensus
    codon: str
    aa: str
    motif: str
    status: str


def _motif(consensus: str, pos: dict, spec: SiteSpec) -> tuple[str, str]:
    """(motif, status) of the residues around the site."""
    if spec.motif is None:
        return "", "ok"
    m0, m1 = 3 * (spec.motif[0] - 1), 3 * spec.motif[1] - 1
    if m0 not in pos or m1 not in pos:
        return "", "ok"
    motif_nt = consensus[pos[m0]:pos[m1] + 1].upper()
    if len(motif_nt) % 3:
        return "", "frameshift in the motif"
    motif = "".join(call_amino_acid(motif_nt[i:i + 3])[:1] or "?"
                    for i in range(0, len(motif_nt), 3))
    if len(motif_nt) != 3 * (spec.motif[1] - spec.motif[0] + 1):
        return motif, "insertion or deletion in the motif"
    return motif, "ok"


def locate(consensus: str, cds: str, spec: SiteSpec) -> Site:
    """The codon of the residue and the motif around it in a consensus."""
    pos = map_positions(consensus, cds)
    codon_ref = [3 * (spec.residue - 1) + i for i in range(3)]
    if not all(p in pos for p in codon_ref):
        return Site(None, "", "", "", "site not covered by the consensus "
                    "or in a gap")
    start = pos[codon_ref[0]]
    if [pos[p] for p in codon_ref] != [start, start + 1, start + 2]:
        return Site(start, "", "", "", "insertion or deletion in the codon")
    codon = consensus[start:start + 3].upper()
    motif, status = _motif(consensus, pos, spec)
    return Site(start, codon, call_amino_acid(codon), motif, status)


def _read_codon(read, start: int) -> str | None:
    """The codon a read carries at reference positions start..start+2,
    or None if it does not cover all three."""
    pairs = {r: q for q, r in read.get_aligned_pairs() if r is not None}
    qpos = [pairs.get(start + i) for i in range(3)]
    if any(q is None for q in qpos):
        return None
    return "".join(read.query_sequence[q] for q in qpos).upper()


def count_codons(bam_path: str, contig: str, start: int,
                 spec: SiteSpec) -> dict:
    """Reads of an IRMA BAM covering the codon at start (0-based): the
    codon they carry (those of spec.codons, and other), and those whose
    alignment begins at most spec.primer_window bases before it (primed
    at a site inside the gene)."""
    primed = spec.primed_codon
    counts = {"reads_at_codon": 0} | {c: 0 for c in spec.codons} \
        | {"other": 0, "primer_start": 0}
    if primed:
        counts[f"primer_start_{primed}"] = 0
    with pysam.AlignmentFile(bam_path) as bam:
        for read in bam.fetch(contig, start, start + 3):
            if read.is_secondary or read.is_supplementary or \
                read.query_sequence is None:
                continue
            codon = _read_codon(read, start)
            if codon is None:
                continue
            counts["reads_at_codon"] += 1
            counts[codon if codon in spec.codons else "other"] += 1
            if read.reference_start >= start - spec.primer_window:
                counts["primer_start"] += 1
                if primed:
                    counts[f"primer_start_{primed}"] += codon == primed
    return counts


def fractions(counts: dict, spec: SiteSpec) -> dict:
    """The share of each counted codon (named by its amino acid), of the
    reads starting at the primer, and the origin of the reads at the
    codon: primer when at least half of them start there."""
    n = counts["reads_at_codon"]
    if not n:
        return {}
    out = {f"fraction_{Seq(c).translate()}": round(counts[c] / n, 4)
           for c in spec.codons}
    share = counts["primer_start"] / n
    return out | {"primer_fraction": round(share, 4),
                  "origin": "primer" if share >= 0.5 else "reads"}


def depth_table(irma_dir: str, contig: str) -> pd.DataFrame | None:
    path = os.path.join(irma_dir, "tables", f"{contig}-coverage.txt")
    if not os.path.exists(path):
        return None
    # keep_default_na=False: the segment name NA is not a missing value
    return pd.read_csv(path, sep="\t", keep_default_na=False,
                       na_values=[""])


def gene_contigs(irma_dir: str, spec: SiteSpec) -> list[str]:
    """The assemblies of the gene in an IRMA run (spec.contig first)."""
    names = [os.path.basename(p)[:-6] for p in glob.glob(os.path.join(
        irma_dir, f"{spec.virus}_{spec.gene}*.fasta"))]
    return sorted(names, key=lambda n: (n != spec.contig, n))


def amended_gene(irma_dir: str, spec: SiteSpec) -> str:
    """The amended consensus of the gene's segment in an IRMA run, or
    ''."""
    files = glob.glob(os.path.join(irma_dir, "amended_consensus",
                                   f"*_{SEGMENTS[spec.gene]}.fa"))
    if not files:
        return ""
    return str(next(SeqIO.parse(files[0], "fasta")).seq)
