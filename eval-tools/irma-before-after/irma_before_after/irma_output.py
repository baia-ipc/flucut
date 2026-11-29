"""Read the output of one IRMA run (module FLU-minion), by segment number.

Coordinates of tables/ and of the VCFs are those of the plain consensus
<virus>_<gene>[_<subtype>].fasta, 1-based. The amended consensus
amended_consensus/<run>_<n>.fa (n = segment number) is derived from it:
N where too few reads support the base (MIN_CONS_SUPPORT), IUPAC codes
for mixed positions (MIN_AMBIG), called indels applied. There is no file
for a segment IRMA did not assemble.
"""

import csv
import glob
import os
import re

from Bio import SeqIO

# segment number -> gene, as in the names of the IRMA files (influenza A)
GENES = {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA", 7: "MP",
         8: "NS"}
SEGMENT = {g: n for n, g in GENES.items()}


def first_sequence(path):
    """The bases (upper case) of the first record of a FASTA file."""
    return str(next(SeqIO.parse(path, "fasta")).seq).upper()


class IrmaRun:
    """One IRMA output folder."""

    def __init__(self, path):
        self.path = path.rstrip("/")

    def segment_name(self, n):
        """The reference name of segment n in this run (e.g. A_HA_H5), or
        None if IRMA assembled no such segment."""
        files = sorted(glob.glob(f"{self.path}/*_{GENES[n]}*.fasta"))
        if not files:
            return None
        return os.path.basename(files[0])[:-len(".fasta")]

    def plain(self, n):
        name = self.segment_name(n)
        if not name:
            return None
        return first_sequence(f"{self.path}/{name}.fasta")

    def amended(self, n):
        files = glob.glob(f"{self.path}/amended_consensus/*_{n}.fa")
        return first_sequence(files[0]) if files else None

    def amended_segments(self):
        """The amended consensus of each segment assembled: segment
        number -> sequence."""
        out = {}
        for path in glob.glob(f"{self.path}/amended_consensus/*.fa"):
            found = re.search(r"_(\d+)\.fa$", path)
            if found:
                out[int(found.group(1))] = first_sequence(path)
        return out

    def _table(self, n, kind):
        name = self.segment_name(n)
        path = f"{self.path}/tables/{name}-{kind}.txt"
        if not name or not os.path.exists(path):
            return []
        with open(path) as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def coverage(self, n):
        """Position -> (depth, consensus base, consensus count, deletions,
        consensus average quality)."""
        out = {}
        for r in self._table(n, "coverage"):
            out[int(r["Position"])] = (
                int(r["Coverage Depth"]), r["Consensus"],
                int(r["Consensus_Count"]), int(r["Deletions"]),
                float(r["Consensus_Average_Quality"]))
        return out

    def alleles(self, n):
        """Position -> {allele: count}, with the total (bases, no
        deletions) under the key "total"."""
        out = {}
        for r in self._table(n, "allAlleles"):
            d = out.setdefault(int(r["Position"]), {})
            d[r["Allele"]] = int(r["Count"])
            d["total"] = int(r["Total"])
        return out

    def variants(self, n):
        """Positions of the variants called by IRMA (the table used for
        the mixed calls): position -> minority allele, frequency."""
        return {int(r["Position"]): (r["Minority_Allele"],
                                     float(r["Minority_Frequency"]))
                for r in self._table(n, "variants")}

    def deletions(self, n):
        """Called deletions: (upstream position, length, frequency)."""
        return [(int(r["Upstream_Position"]), int(r["Length"]),
                 float(r["Frequency"]))
                for r in self._table(n, "deletions")
                if r["Called"] == "TRUE"]

    def insertions(self, n):
        """Called insertions: (upstream position, bases, frequency)."""
        return [(int(r["Upstream_Position"]), r["Insert"],
                 float(r["Frequency"]))
                for r in self._table(n, "insertions")
                if r["Called"] == "TRUE"]

    def vcf(self, n):
        """Position -> list of (ref, alt, allele frequency) of the VCF."""
        name = self.segment_name(n)
        path = f"{self.path}/{name}.vcf"
        out = {}
        if not name or not os.path.exists(path):
            return out
        with open(path) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                info = dict(kv.split("=", 1)
                            for kv in c[7].split(";") if "=" in kv)
                afs = info.get("AF", "").split(",")
                for alt, af in zip(c[4].split(","), afs):
                    freq = float(af) if af not in ("", ".") else None
                    out.setdefault(int(c[1]), []).append((c[3], alt, freq))
        return out

    def read_counts(self):
        """Reads IRMA assigned to each segment (tables/READ_COUNTS.txt,
        records 4-<name>): segment name -> reads."""
        path = f"{self.path}/tables/READ_COUNTS.txt"
        out = {}
        if os.path.exists(path):
            with open(path) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r["Record"].startswith("4-"):
                        out[r["Record"][2:]] = int(r["Reads"])
        return out
