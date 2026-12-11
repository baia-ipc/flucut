#!/usr/bin/env python3
"""Genomes whose haemagglutinin carries each motif of the OFFLU list.

The cleavage site of the haemagglutinin of a genome is replaced by one
motif at a time, the rest of the genome staying as it is, so that reads
simulated from it show what flucut reads at a site of that length and
spelling. Besides the listed motifs, a series of motifs which lengthen
the low pathogenic H5 site by 0 to 16 residues says how long a site can
be before the window of flucut is too short.

Usage:
    make_site_genomes.py <cleavage_motifs.yaml> <genome.fasta> <out dir>

Writes <out dir>/<id>/genome.fasta for every motif and
<out dir>/truth.tsv: id, kind (listed or inserted), motif, the residues
before the fusion peptide as the genome now carries them (20 of them, the
wide window) and the 8 of the site.

The genome is the one of the simulated sets (simulated_error_rates): the
haemagglutinin of an H5N1 virus (genome.md of read-simulation). Every
motif goes into that haemagglutinin, H7 motifs too: what is measured is
the reading of a site, not of a subtype.
"""

import os
import sys

import panel_listing as listing
from studylib.tables import write_tsv

# the codon of each residue: A/G-rich where the viruses are (R, E, K),
# one codon for the others
CODON = {"A": "GCA", "C": "TGT", "D": "GAT", "E": "GAG", "F": "TTT",
         "G": "GGA", "H": "CAT", "I": "ATA", "K": "AAA", "L": "CTA",
         "M": "ATG", "N": "AAT", "P": "CCA", "Q": "CAA", "R": "AGA",
         "S": "AGC", "T": "ACA", "V": "GTT", "W": "TGG", "Y": "TAT"}

WIDE_AA = 20
SITE_AA = 8

# the low pathogenic H5 site, lengthened by residues of a basic run
LOW_H5 = ("PQRE", "TR")
INSERT = "KRRKRKKRRKRKKRRKR"


def encode(residues: str) -> str:
  return "".join(CODON[r] for r in residues)


def site_of(seq: str) -> tuple[int, int, str]:
  """The frame, the residue index of the fusion peptide, and the protein
  of the one frame in which the record carries it."""
  for frame in range(3):
    protein = listing.translate(seq[frame:])
    m = listing.FUSION.search(protein)
    if m:
      return frame, m.start(), protein
  raise SystemExit("no fusion peptide in the haemagglutinin")


def with_motif(seq: str, motifs: list[dict], motif: str) -> tuple[str, str]:
  """The haemagglutinin carrying <motif> in place of its own listed one,
  and the 20 residues before the fusion peptide it now carries."""
  frame, fp, protein = site_of(seq)
  _, own = listing.find(motifs, protein[fp - WIDE_AA:fp])
  old = len(own["motif"])
  start = frame + 3 * (fp - old)
  new = seq[:start] + encode(motif) + seq[frame + 3 * fp:]
  frame, fp, protein = site_of(new)
  return new, protein[fp - WIDE_AA:fp]


def fasta_with(path: str, name_part: str, new_seq: str, out: str) -> None:
  with open(out, "w") as f:
    for name, seq in listing.fasta(path):
      f.write(f">{name}\n{new_seq if name_part in name else seq}\n")


def main() -> None:
  motifs_path, genome, out = sys.argv[1:4]
  motifs = listing.read_motifs(motifs_path)
  ha_name = next(n for n, _ in listing.fasta(genome) if "segment 4" in n)
  ha = dict(listing.fasta(genome))[ha_name]
  wanted = [("listed", m, f"listed_{i:03d}") for i, m in enumerate(
      sorted({r["motif"] for r in motifs}, key=lambda m: (len(m), m)))]
  wanted += [("inserted", LOW_H5[0] + INSERT[:n] + LOW_H5[1],
              f"inserted_{n:02d}") for n in range(17)]
  rows = []
  for kind, motif, ident in wanted:
    new, wide = with_motif(ha, motifs, motif)
    os.makedirs(os.path.join(out, ident), exist_ok=True)
    fasta_with(genome, "segment 4", new, os.path.join(out, ident,
                                                      "genome.fasta"))
    rows.append({"id": ident, "kind": kind, "motif": motif,
                 "length": len(motif), "wide": wide,
                 "site": wide[-SITE_AA:]})
  write_tsv(os.path.join(out, "truth.tsv"), rows)
  print(f"{len(rows)} genomes in {out}")


if __name__ == "__main__":
  main()
