#!/usr/bin/env python3
"""Step 2: screen records for a motif, six frames, and report one residue.

The motif is a regular expression over the translation; the residue
reported is its capture group <group>. A record with several hits keeps its
first. A positive control must come back with the variant residue, or the
script exits with an error.

Usage: screen_motif.py <records.fasta> <motif-regex> <group> <variant-residue>
                       <control-accession> <out.tsv> <tally.tsv>

out.tsv:   accession, residue, frame (strand + frame), codon_nt (1-based
           position of the residue's codon on that strand), codon, peptide
tally.tsv: residue, records (and "no motif" for records without a hit)
"""
import collections
import re
import sys

B = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {B[i >> 4] + B[(i >> 2) & 3] + B[i & 3]: a for i, a in enumerate(AA)}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def records(path):
    acc, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if acc:
                yield acc, "".join(seq)
            acc, seq = line[1:].split()[0], []
        elif acc:
            seq.append(line.strip())
    if acc:
        yield acc, "".join(seq)


def first_hit(seq, pattern, group):
    seq = seq.upper()
    for strand, s in (("+", seq), ("-", seq.translate(COMP)[::-1])):
        for fr in range(3):
            p = translate(s[fr:])
            m = pattern.search(p)
            if m:
                nt = fr + m.start(group) * 3
                return (m.group(group), strand + str(fr), nt + 1,
                        s[nt:nt + 3], m.group(0))
    return None


def main():
    fa, motif, group, variant, control, out_tsv, tally_tsv = sys.argv[1:8]
    pattern, group = re.compile(motif), int(group)
    tally = collections.Counter()
    found_control = None
    with open(out_tsv, "w") as o:
        o.write("accession\tresidue\tframe\tcodon_nt\tcodon\tpeptide\n")
        for acc, seq in records(fa):
            hit = first_hit(seq, pattern, group)
            if hit is None:
                tally["no motif"] += 1
                continue
            tally[hit[0]] += 1
            o.write("\t".join((acc,) + tuple(str(x) for x in hit)) + "\n")
            if acc == control:
                found_control = hit[0]
    with open(tally_tsv, "w") as o:
        o.write("residue\trecords\n")
        for r, n in sorted(tally.items(), key=lambda x: -x[1]):
            o.write("%s\t%d\n" % (r, n))
    if found_control != variant:
        sys.exit("positive control %s returned %r, expected %r: the screen "
                 "is not trusted" % (control, found_control, variant))
    print("control %s: %s" % (control, found_control), file=sys.stderr)


if __name__ == "__main__":
    main()
