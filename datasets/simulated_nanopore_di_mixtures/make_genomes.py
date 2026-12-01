#!/usr/bin/env python3
"""The genomes of the simulation, from those of the DIPScan simulations.

Usage:
  make_genomes.py <consensus dir> <deletions.tsv> <outdir>

<consensus dir> holds the consensus of each genome DIPScan simulated
from (<id>.fasta, 8 segments; dipscan_analysis, simulations/data/
consensus); <deletions.tsv> is
code/datasets/dipscan_simulated_mixtures/deletions.tsv, against which the draws are checked.

For each influenza A genome:

  full    the consensus, its 12 masked bases at the 5' end and 13 at the
          3' end replaced by the conserved termini (Uni12: AGCGAAAGCAGG
          in segments 1-3, AGCAAAAGCAGG in 4-8; Uni13 site:
          CCTTGTTTCTACT). This is the truth.
  di      DIPScan's genome with the deletion: the same seeded draws as
          its simulations/random_dips.py (segment among PB2, PB1, PA,
          then the deleted stretch, by random.seed(<id>)) and
          simulations/random_mutations.py (1 to 10 substitutions on the
          segment with the deletion, by random.seed(<id>) again), made on
          the masked consensus as DIPScan made them, then the termini
          restored.
  di2     the same, with a second, short deletion (20 to 35 bases) in
          one flank, 30 to 200 bases from the junction, as many deletion
          reads of real samples carry (seeded by "<id>-second"); in the
          longer flank.

Writes <outdir>/<id>.{full,di,di2}.fasta (headers "<name> segment <n>",
as benchmark/simulation/simulate.py of flucut needs) and <outdir>/genomes.tsv: per
genome the segment, the deleted stretch and the second deletion (1-based,
inclusive, on the full segment), the substitutions (1-based position on
the full segment, base of the full genome, base of the DI genome).
"""

import csv
import os
import random
import sys

SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
UNI12 = {1: "AGCGAAAGCAGG", 2: "AGCGAAAGCAGG", 3: "AGCGAAAGCAGG"}
UNI12_OTHER = "AGCAAAAGCAGG"
UNI13_SITE = "CCTTGTTTCTACT"


def read_fasta(path):
    out = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                out.append([line[1:], []])
            elif out:
                out[-1][1].append(line)
    return [(h, "".join(s)) for h, s in out]


def termini(seq, number):
    """The masked ends replaced by the conserved termini."""
    left = UNI12.get(number, UNI12_OTHER)
    assert seq.startswith("N" * 12) and seq.endswith("N" * 13), seq[:20]
    return left + seq[12:-13] + UNI13_SITE


def restore(di, start, end, length, number):
    """The termini restored on the DI segment (0-based deleted stretch
    start..end of a full segment of length): the bases of each terminus
    that the deletion left in place; a substitution drawn there is
    replaced by the terminus, as the primer would replace it."""
    left = UNI12.get(number, UNI12_OTHER)
    k5 = min(start, 12)
    k3 = min(13, length - 1 - end)
    return left[:k5] + di[k5:len(di) - k3] + UNI13_SITE[13 - k3:]


def dipscan_draws(gid, records):
    """The deletion and substitutions of DIPScan's seeded scripts, on the
    masked consensus: (segment, 0-based start, end inclusive, the DI
    sequence of that segment, the substituted positions on it)."""
    random.seed(int(gid))  # random_dips.py
    segment = random.choice(["PB2", "PB1", "PA"])
    header, seq = next((h, s) for h, s in records if segment in h)
    start = random.randint(0, len(seq) - 1)
    end = random.randint(start, len(seq) - 1)
    di = seq[:start] + seq[end + 1:]
    random.seed(int(gid))  # random_mutations.py
    count = random.choice(range(1, 11))
    positions = random.sample(range(len(di)), count)
    di = list(di)
    for p in positions:
        while True:
            b = random.choice("ATCG")
            if b != di[p]:
                di[p] = b
                break
    return segment, start, end, "".join(di), positions


def second_deletion(gid, start, end, length):
    """A short deletion in the longer flank, 30 to 200 bases from the
    junction (0-based start and end inclusive, on the full segment)."""
    rng = random.Random(f"{gid}-second")
    size = rng.randint(20, 35)
    gap = rng.randint(30, 200)
    flank = max(start, length - 1 - end)
    gap = min(gap, flank - size - 20)  # 20 bases of the flank left beyond
    if start >= length - 1 - end:  # left flank longer: before the junction
        e = start - 1 - gap
        return e - size + 1, e
    s = end + 1 + gap
    return s, s + size - 1


def main():
    cons_dir, table, outdir = sys.argv[1:4]
    os.makedirs(outdir, exist_ok=True)
    with open(table) as f:
        expected = {r["genome"]: r for r in csv.DictReader(
            (x for x in f if not x.startswith("#")), delimiter="\t")}
    rows = []
    for gid, exp in sorted(expected.items()):
        if exp["subtype"].startswith("B"):
            continue  # influenza A only (README)
        records = read_fasta(os.path.join(cons_dir, f"{gid}.fasta"))
        segment, start, end, di_seq, positions = dipscan_draws(gid, records)
        assert segment in exp["segment"], (gid, segment, exp["segment"])
        assert len(positions) == int(exp["substitutions"]), gid
        number = SEGMENTS.index(segment) + 1
        full = {}
        for h, s in records:
            n = next(i + 1 for i, g in enumerate(SEGMENTS)
                     if h.endswith(f"_{g}"))
            full[n] = (h.split()[-1], termini(s, n))
        seg_full = full[number][1]
        # the substitutions, on the full segment (1-based)
        subs = []
        for p in sorted(positions):
            q = p if p < start else p + (end - start + 1)
            if 12 <= q < len(seg_full) - 13:  # not under a primer
                subs.append((q + 1, seg_full[q], di_seq[p]))
        di_term = restore(di_seq, start, end, len(seg_full), number)
        s2, e2 = second_deletion(gid, start, end, len(seg_full))
        # the second deletion on the DI segment: shift if after the junction
        if s2 > end:
            ds, de = s2 - (end - start + 1), e2 - (end - start + 1)
        else:
            ds, de = s2, e2
        di2_term = di_term[:ds] + di_term[de + 1:]
        for name, seg_seq in (("full", None), ("di", di_term),
                              ("di2", di2_term)):
            with open(os.path.join(outdir, f"{gid}.{name}.fasta"), "w") as f:
                for n in range(1, 9):
                    label, s = full[n]
                    if n == number and seg_seq is not None:
                        s = seg_seq
                    f.write(f">{gid}_{label} segment {n}\n{s}\n")
        rows.append({"genome": gid, "subtype": exp["subtype"],
                     "segment": segment, "segment_number": number,
                     "length": len(seg_full),
                     "deletion": f"{start + 1}-{end + 1}",
                     "deletion_length": end - start + 1,
                     "dipscan_positions": exp["positions"],
                     "dipscan_coordinates": exp["coordinates"],
                     "second_deletion": f"{s2 + 1}-{e2 + 1}",
                     "substitutions": ";".join(
                         f"{p}:{a}>{b}" for p, a, b in subs)})
    with open(os.path.join(outdir, "genomes.tsv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main()
