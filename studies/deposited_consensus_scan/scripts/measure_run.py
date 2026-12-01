#!/usr/bin/env python3
"""Step 4: the reads of one run at one site of a reference record.

The codon at the site is masked (NNN) in the reference and the reads are
mapped with minimap2. Reads are classified by the leftmost reference
position of their alignment:

  primed    starts within <window> of the primer site (codon start minus
            <site-offset>) and covers the codon
  spanning  starts before the site by more than <window> and covers the codon

and the residue (translated codon) each carries is counted. Enrichment is
the number of alignments starting in the site window over the median of the
same-width window over all positions of the record.

Usage: measure_run.py <run> <record.fasta> <codon_nt> <preset> <site_offset>
                      <window> <out-prefix> <reads.fastq>...
Writes <out-prefix>.summary.tsv (one row) and <out-prefix>.codons.tsv.
preset: sr (Illumina) or map-ont (Nanopore).
"""
import collections
import re
import statistics
import subprocess
import sys

from screen_motif import CODON

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def read_fasta(path):
    name, seq = None, []
    for l in open(path):
        if l.startswith(">"):
            name = l[1:].split()[0]
        else:
            seq.append(l.strip().upper())
    return name, "".join(seq)


def codon_of(read, pos, cigar, c0):
    """Read bases aligned to reference positions c0..c0+2 (1-based), or None."""
    ref, q, out = pos, 0, {}
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for k in range(n):
                if c0 <= ref + k <= c0 + 2:
                    out[ref + k] = read[q + k]
            ref += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            ref += n
    if len(out) < 3:
        return None
    return "".join(out[c0 + i] for i in range(3)).upper()


def main():
    run, fa, c0, preset, offset, window, prefix = sys.argv[1:8]
    c0, offset, window = int(c0), int(offset), int(window)
    reads = sys.argv[8:]
    name, seq = read_fasta(fa)
    masked = seq[:c0 - 1] + "NNN" + seq[c0 + 2:]
    ref_path = prefix + ".masked.fa"
    open(ref_path, "w").write(">%s\n%s\n" % (name, masked))
    site = c0 - offset
    starts = collections.Counter()
    codons = collections.Counter()
    total = mapped = 0
    for rp in reads:
        p = subprocess.Popen(["minimap2", "-a", "-x", preset, "--secondary=no",
                              "-t", "4", ref_path, rp], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, text=True)
        for line in p.stdout:
            if line[0] == "@":
                continue
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            if flag & 0x100 or flag & 0x800:
                continue
            total += 1
            if flag & 4:
                continue
            mapped += 1
            pos = int(f[3])
            starts[pos] += 1
            cls = ("primed" if abs(pos - site) <= window else
                   "spanning" if pos < site - window else None)
            if cls is None:
                continue
            read = f[9]
            cod = codon_of(read, pos, f[5], c0)
            codons[(cls, cod or "not covered")] += 1
        p.wait()
    length = len(seq)
    wins = [sum(starts[x] for x in range(i, i + 2 * window + 1))
            for i in range(1, length - 2 * window + 1)]
    at_site = sum(starts[x] for x in range(site - window, site + window + 1))
    med = statistics.median(wins) if wins else 0

    def by_class(cls):
        tot = covered = 0
        res = collections.Counter()
        for (c, cod), n in codons.items():
            if c != cls:
                continue
            tot += n
            if cod != "not covered":
                covered += n
                res[CODON.get(cod, "X")] += n
        return tot, covered, res

    with open(prefix + ".codons.tsv", "w") as o:
        o.write("run\tclass\tcodon\treads\n")
        for (c, cod), n in sorted(codons.items(), key=lambda x: (x[0][0], -x[1])):
            o.write("%s\t%s\t%s\t%d\n" % (run, c, cod, n))
    with open(prefix + ".summary.tsv", "w") as o:
        o.write("run\treads\tmapped\tprimed\tprimed_covering\tprimed_residues\t"
                "spanning\tspanning_covering\tspanning_residues\t"
                "starts_at_site\tstarts_median_window\tfold\n")
        row = [run, total, mapped]
        for cls in ("primed", "spanning"):
            t, cv, res = by_class(cls)
            row += [t, cv, ";".join("%s=%d" % kv for kv in res.most_common()) or "-"]
        row = row[:3] + row[3:6] + row[6:9]
        row += [at_site, "%g" % med, "%.1f" % (at_site / med) if med else "NA"]
        o.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
