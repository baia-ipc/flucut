#!/usr/bin/env python3
"""
Why flucut misses the internal priming sites it misses: the probe it
would read there, against its references.

For every site of sites/recurrent_read_by_read.tsv beyond the terminal
window with at least MIN_ENDS ends and less than half of them found,
and for each sample with at least MIN_SAMPLE_ENDS ends there, the probe
flucut reads after the primer (32 template bases; at a 3' site the 32
before it, reverse complemented) is taken from the sample's consensus
(IRMA on the raw reads), and aligned to every reference of the segment
in each reference set given. flucut locates a probe with at most 20%
errors (6 of 32), counting the sequencing errors of the read on top of
the differences counted here.

Usage:
    missed_sites.py <results_dir> <name>=<references.fasta>...

Writes sites/missed_site_probes.tsv (one row per site, sample and
reference set: best reference, its differences from the probe, the
share of the site's ends flucut found in that sample) and prints the
median differences per site.
"""

import glob
import os
import sys

import edlib
import pandas as pd

from summaries import read_table, sample_rows

MIN_ENDS = 5000
MIN_SAMPLE_ENDS = 100
NEAR = 60
PROBE = 32
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
GENES = {"PB2": "(PB2)", "PB1": "(PB1)", "PA": "(PA)", "HA": "(HA)",
         "NP": "(NP)", "NA": "(NA)", "M": "segment 7", "NS": "segment 8"}
IRMA_FILES = {"PB2": "A_PB2", "PB1": "A_PB1", "PA": "A_PA", "HA": "A_HA*",
              "NP": "A_NP", "NA": "A_NA*", "M": "A_MP", "NS": "A_NS"}


def fasta(path: str) -> list[tuple[str, str, str]]:
    records, name, desc, seq = [], None, "", []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    records.append((name, desc, "".join(seq).upper()))
                name, desc, seq = line[1:].split()[0], line[1:], []
            else:
                seq.append(line)
    if name:
        records.append((name, desc, "".join(seq).upper()))
    return records


def segment_of(desc: str) -> str | None:
    for gene, key in GENES.items():
        if key in desc:
            return gene
    return None


def consensus(irma_dir: str, gene: str) -> str | None:
    """The consensus of a segment in an IRMA run (None: no run, or no
    consensus of that segment)."""
    if not irma_dir:
        return None
    pattern = os.path.join(irma_dir, IRMA_FILES[gene] + ".fasta")
    paths = sorted(glob.glob(pattern))
    return fasta(paths[0])[0][2] if paths else None


def position_map(ref: str, seq: str) -> list[int | None]:
    """For each base of `ref`, the index of the base of `seq` aligned to
    it (None: deleted)."""
    hit = edlib.align(ref, seq, mode="HW", task="path")
    cigar = edlib.getNiceAlignment(hit, ref, seq)
    out, i, j = [], 0, hit["locations"][0][0]
    for a, b in zip(cigar["query_aligned"], cigar["target_aligned"]):
        if a != "-":
            out.append(j if b != "-" else None)
            i += 1
        if b != "-":
            j += 1
    return out


def probe_at(cons: str, ref: str, end: str, position: int) -> str | None:
    """The probe flucut would read at a site of the mapping reference
    (1-based position of the template base next to the primer)."""
    mapping = position_map(ref, cons)
    at = mapping[position - 1] if position - 1 < len(mapping) else None
    if at is None:
        return None
    if end == "5'":
        probe = cons[at:at + PROBE]
    else:
        probe = cons[max(0, at - PROBE + 1):at + 1][::-1].translate(
            COMPLEMENT)
    return probe if len(probe) == PROBE else None


def best_match(probe: str, refs: list, end: str) -> tuple:
    """(differences, reference) of the best of `refs` for a probe; a 3'
    probe is aligned to the minus strand."""
    target = probe if end == "5'" else probe[::-1].translate(COMPLEMENT)
    best = (PROBE, ".")
    for name, seq in refs:
        d = edlib.align(target, seq, mode="HW", task="distance")[
            "editDistance"]
        if 0 <= d < best[0]:
            best = (d, name)
    return best


def main(results: str, sets: list[str]) -> None:
    ref_sets = {}
    for item in sets:
        name, path = item.split("=", 1)
        by_gene: dict[str, list] = {}
        for rname, desc, seq in fasta(path):
            gene = segment_of(desc)
            if gene:
                by_gene.setdefault(gene, []).append((rname, seq))
        ref_sets[name] = by_gene
    untrimmed = {row["sample_id"]: row.get("irma_untrimmed_dir", "")
                 for row in sample_rows()}
    # the mapping's references are records of the set the summaries name
    mapping_refs = {name: seq for name, _, seq in fasta(read_table(
        f"{results}/window_sweep/flucut_references.tsv").fasta.iloc[0])}
    recurrent = read_table(f"{results}/sites/recurrent_read_by_read.tsv")
    missed = recurrent[(recurrent.mapping_distance > NEAR)
                       & (recurrent.ends_mapping >= MIN_ENDS)
                       & (recurrent.found_share < 0.5)]
    per_sample = read_table(f"{results}/sites/sites_read_by_read.tsv")
    rows = []
    for site in missed.itertuples():
        here = per_sample[(per_sample.end == site.end)
                          & (per_sample.mapping_reference
                             == site.mapping_reference)
                          & ((per_sample.mapping_position - site.position)
                             .abs() <= 5)
                          & (per_sample.ends_mapping >= MIN_SAMPLE_ENDS)]
        for s in here.itertuples():
            cons = consensus(untrimmed.get(s.sample_id, ""), site.segment)
            ref = mapping_refs.get(site.mapping_reference)
            probe = probe_at(cons, ref, site.end, s.mapping_position) \
                if cons and ref else None
            for set_name, by_gene in ref_sets.items():
                d, best = best_match(probe, by_gene.get(site.segment, []),
                                     site.end) if probe else (None, ".")
                rows.append({"site": f"{site.segment} {site.end} "
                                     f"{site.position}",
                             "sample_id": s.sample_id,
                             "ends_mapping": s.ends_mapping,
                             "found_share": s.found_share,
                             "probe": probe or ".",
                             "reference_set": set_name,
                             "best_reference": best,
                             "differences": d})
    table = pd.DataFrame(rows)
    table.to_csv(f"{results}/sites/missed_site_probes.tsv", sep="\t",
                 index=False)
    summary = table.groupby(["site", "reference_set"]).agg(
        samples=("sample_id", "nunique"),
        median_differences=("differences", "median"),
        samples_over_6=("differences", lambda d: int((d > 6).sum())),
        samples_found_half=("found_share", lambda f: int((f >= 0.5).sum())))
    print(summary.to_string())


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
