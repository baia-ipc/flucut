"""The table of one codon site in the IRMA runs of a sample.

One row per IRMA run: the call at the codon (in the plain and in the
amended consensus, the one IRMA reports), the motif around it, the depth
of the gene, and the reads carrying each codon there (codon_site.py).
The residue, the gene and the reference come from the settings
(`pipeline: site:` of the dataset file).
"""

import os

import pandas as pd
from Bio import SeqIO
from loguru import logger

from sample_runner.cds_alignment import call_amino_acid, reference_cds
from sample_runner.codon_site import (SiteSpec, amended_gene,
                                      count_codons, depth_table,
                                      fractions, gene_contigs, locate)
from sample_runner.settings import load_settings


def amended_call(amended: str, consensus: str, site, cds: str,
                 spec: SiteSpec) -> dict:
    """The call in the amended consensus, the one IRMA reports. It has
    the length of the plain consensus unless IRMA applied an indel: the
    site is then at the same place; otherwise it is aligned again.
    Positions with too little support are N in it."""
    if not amended:
        return {"codon": site.codon, "aa": site.aa, "motif": site.motif,
                "status": site.status + " (no amended consensus)"}
    if len(amended) == len(consensus) and site.codon_start is not None:
        start = site.codon_start
        codon = amended[start:start + 3].upper()
        called = site.__class__(start, codon, call_amino_acid(codon),
                                site.motif, site.status)
    else:
        called = locate(amended, cds, spec)
    status = called.status
    if "N" in called.codon:
        status = "site masked (N) in the IRMA consensus: too few reads"
    return {"codon": called.codon, "aa": "" if "N" in called.codon
            else called.aa, "motif": called.motif, "status": status}


def depth_columns(irma_dir: str, contig: str, site) -> dict:
    """Median and mean depth of the contig, and the depth at the codon."""
    depth = depth_table(irma_dir, contig)
    if depth is None:
        return {}
    values = depth["Coverage Depth"]
    row = {"median_depth": float(values.median()),
           "mean_depth": round(float(values.mean()), 1)}
    if site.codon_start is not None and site.codon_start < len(values):
        row["depth_at_codon"] = int(values.iloc[site.codon_start])
    return row


def analyse_run(label: str, irma_dir: str, cds: str,
                spec: SiteSpec) -> dict:
    """Site call, read counts and depth of one IRMA run."""
    row = {"label": label, "irma_dir": irma_dir}
    if not os.path.isdir(irma_dir):
        return row | {"status": "no IRMA output"}
    contigs = gene_contigs(irma_dir, spec)
    if not contigs:
        return row | {"status": f"no {spec.gene} assembled"}
    contig = contigs[0]
    consensus = str(next(SeqIO.parse(
        os.path.join(irma_dir, f"{contig}.fasta"), "fasta")).seq)
    site = locate(consensus, cds, spec)
    gene = spec.gene.lower()
    row |= {f"{gene}_contigs": ",".join(contigs),
            f"{gene}_length": len(consensus),
            "consensus_codon": site.codon, "consensus_aa": site.aa}
    row |= amended_call(amended_gene(irma_dir, spec), consensus, site, cds,
                        spec)
    row |= depth_columns(irma_dir, contig, site)
    bam = os.path.join(irma_dir, f"{contig}.bam")
    if site.codon_start is not None and os.path.exists(bam):
        counts = count_codons(bam, contig, site.codon_start, spec)
        row |= counts | fractions(counts, spec)
    return row


def call_site(dataset: str, output: str, runs: list[str],
              sample: str) -> None:
    spec = load_settings(dataset).site
    cds = reference_cds(spec.reference, spec.record)
    rows = []
    for item in runs:
        label, _, path = item.partition("=")
        logger.info(f"{sample} {label}: {path}")
        rows.append({"sample_id": sample} | analyse_run(label, path, cds,
                                                        spec))
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
