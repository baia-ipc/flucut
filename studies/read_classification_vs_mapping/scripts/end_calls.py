#!/usr/bin/env python3
"""
Every amplicon end of every sample, with the call of each method and
its distance from the segment terminus, from the stored per-read tables
(nothing is mapped and flucut is not run again).

For each sample this joins, read by read, the amplicons of the mapping
(`reads.tsv.gz` of flucut-posthoc) with the tags flucut wrote in the
titles of its reads, as flucut-posthoc does (flucut_tags.compare_read):
the parts of a read are compared with its amplicons when there are as
many of each. Each end is counted with

- the call of flucut (terminal, internal, not located, no primer) and
  the distance of its probe from the terminus, in template bases after
  the conserved terminus (flucut counts from the first base of its
  reference record; the bases of the terminus a record carries are
  subtracted, see flucut_references.py);
- the call of the mapping (terminal, internal, no primer) at the end
  with the primer of that terminus, and the distance of that end from
  the terminus in the same units; or why it was not compared.

Distances are clipped to [-20, 61]; 61 stands for "more than 60". An end
the mapping calls terminal is given a distance of at most 10 (its own
window), which keeps the few ends whose flank was too short to align
(placed at the terminus by the check) terminal at every window.

The stored mapping rows do not say where a read held an amplicon that
does not map, so a read whose parts flucut writes in another number
than the mapping's influenza amplicons is "not compared" here, whether
flucut-posthoc counted it as split differently or as joined to an
amplicon that is not influenza. check_end_calls.py measures how far
this moves the counts from those of the summaries.

Usage:
    end_calls.py [-j <n>] <flucut_references.tsv> <out_dir>

Writes, for each sample, <out_dir>/<run>__<barcode>.ends.tsv.gz (counts
by end, segment, both calls and both distances) and .sites.tsv.gz (the
ends either method calls internal, or flucut internal and the mapping
without a primer, by position on each method's reference), and
<out_dir>/consistency.tsv (per sample: ends whose stored call differs
from the one recomputed from their distance).
"""

import csv
import gzip
import json
import os
import subprocess
import sys
from collections import Counter
from multiprocessing import Pool

from summaries import load_summaries

DMIN, DMAX = -20, 61
MAPPING_WINDOW = 10        # the window of the mapping summaries
NOT_COMPARED = "not compared: parts and amplicons differ"
KIND = {"Uni12": "12", "Uni13": "13"}
TAGS = (("fl", "ol", "ml"), ("fr", "or", "mr"))   # 5', 3'
CALL = {"terminal": "terminal", "internal": "internal",
        "unknown": "not located"}


def clip(d: int) -> int:
    return max(DMIN, min(DMAX, d))


def load_flucut_refs(path: str) -> dict[str, dict]:
    refs: dict[str, dict] = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            refs.setdefault(row["fasta"], {})[row["reference"]] = (
                int(row["length"]), int(row["terminus_12_bases"]),
                int(row["terminus_13_bases"]))
    return refs


def titles(path: str):
    """The titles of the records of a gzipped FASTQ file."""
    proc = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE,
                            text=True, bufsize=1 << 20)
    for i, line in enumerate(proc.stdout):
        if i % 4 == 0:
            yield line.rstrip("\n")
    if proc.wait() != 0:
        raise RuntimeError(f"cannot read {path}")


def flucut_end(tags: dict, found: str, origin: str, mapped: str,
               refs: dict, window: int, bad: Counter) -> tuple:
    """(call, distance, reference, 1-based position) of one end."""
    if found not in tags:
        return ("no primer", None, ".", ".")
    call = CALL[tags.get(origin, "unknown")]
    if mapped not in tags:
        return (call, None, ".", ".")
    ref, pos, strand = tags[mapped].rsplit(":", 2)
    length, t12, t13 = refs[ref]
    at = int(pos) - 1
    raw = at if strand == "+" else length - 1 - at
    bad["flucut ends located"] += 1
    if (call == "terminal") != (raw < window):
        bad["flucut call not that of its distance"] += 1
    return (call, clip(raw - (t12 if strand == "+" else t13)), ref,
            int(pos))


def load_flucut(path: str, refs: dict, window: int, bad: Counter
                ) -> dict[str, list]:
    """The parts flucut wrote for each read, in order: for each part the
    5' and the 3' end as given by flucut_end()."""
    parts: dict[str, list] = {}
    for title in titles(path):
        head, _, tagtext = title.partition("\t")
        name = head[1:].split(" ", 1)[0]
        tags = dict(f.split(":Z:", 1) for f in tagtext.split("\t")
                    if ":Z:" in f)
        k = 1
        if "sp" in tags:
            k = int(tags["sp"].partition("/")[0])
            name = name.rpartition("_")[0]
        ends = tuple(flucut_end(tags, *t, refs, window, bad) for t in TAGS)
        parts.setdefault(name, []).append((k, ends))
    return {n: [e for _, e in sorted(p)] for n, p in parts.items()}


def mapping_rows(path: str):
    """The rows of reads.tsv.gz, grouped by read: (name, rows)."""
    with gzip.open(path, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        name, group = None, []
        for row in reader:
            if row[0] != name:
                if group:
                    yield name, group
                name, group = row[0], []
            group.append(row)
        if group:
            yield name, group


def mapping_end(row: list, kind: str, ref: tuple, bad: Counter) -> tuple:
    """(call, distance, 1-based position) of the end of a unit with the
    primer of terminus `kind` (12: 5', 13: 3'), the usual side first;
    without such a primer, the position of the usual side."""
    length, t12, t13 = ref
    sides = ((6, 7, 9, "left"), (10, 11, 13, "right"))
    if kind == "13":
        sides = sides[::-1]
    for pos_i, primer_i, origin_i, side in sides:
        if KIND.get(row[primer_i]) == kind:
            at = int(row[pos_i]) - 1
            d = at - t12 if side == "left" else length - 1 - t13 - at
            origin = row[origin_i]
            bad["mapping ends with a primer"] += 1
            if (origin == "terminal") != (d <= MAPPING_WINDOW):
                bad["mapping call not that of its distance"] += 1
            if origin == "terminal":
                d = min(d, MAPPING_WINDOW)
            return (origin, clip(d), int(row[pos_i]))
    return ("no primer", None, int(row[sides[0][0]]))


def sample_tables(job: tuple) -> tuple[str, Counter]:
    sid, posthoc_dir, flucut_reads, flucut_refs, window, out = job
    s_refs = {}
    with open(os.path.join(posthoc_dir, "posthoc_summary.json")) as handle:
        summary = json.load(handle)
    for r in summary["references"]:
        s_refs[r["name"]] = (r["length"], r["terminus_12_bases"],
                             r["terminus_13_bases"], r["gene"])
    bad: Counter = Counter()
    flucut = load_flucut(flucut_reads, flucut_refs, window, bad)
    ends: Counter = Counter()
    sites: Counter = Counter()
    for name, rows in mapping_rows(os.path.join(posthoc_dir,
                                                "reads.tsv.gz")):
        parts = flucut.get(name)
        if parts is None:
            continue
        unmapped = rows[0][1] == "0"
        same = not unmapped and len(parts) == len(rows)
        for i, part in enumerate(parts):
            for e, (end, kind) in enumerate((("5'", "12"), ("3'", "13"))):
                f_call, f_d, f_ref, f_pos = part[e]
                if not same:
                    truth = "unmapped: " + rows[0][16] if unmapped \
                        else NOT_COMPARED
                    ends[end, ".", f_call, f_d, truth, None] += 1
                    continue
                row = rows[i]
                length, t12, t13, gene = s_refs[row[4]]
                m_call, m_d, m_pos = mapping_end(row, kind,
                                                 (length, t12, t13), bad)
                ends[end, gene, f_call, f_d, m_call, m_d] += 1
                if "internal" in (m_call, f_call):
                    sites[end, gene, row[4], m_pos, m_call, m_d, row[16],
                          f_call, f_d, f_ref, f_pos] += 1
    name = sid.replace("/", "__")
    write(os.path.join(out, name + ".ends.tsv.gz"),
          "end\tsegment\tflucut\tflucut_distance\tmapping"
          "\tmapping_distance\tends", ends)
    write(os.path.join(out, name + ".sites.tsv.gz"),
          "end\tsegment\tmapping_reference\tmapping_position\tmapping"
          "\tmapping_distance\tmapping_category\tflucut\tflucut_distance"
          "\tflucut_reference\tflucut_position\tends", sites)
    return sid, bad


def _text(v) -> str:
    return "." if v is None else str(v)


def write(path: str, header: str, counts: Counter) -> None:
    lines = sorted("\t".join(map(_text, k)) + f"\t{n}\n"
                   for k, n in counts.items())
    with open(path, "wb") as raw, \
            gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
        handle.write((header + "\n" + "".join(lines)).encode())


def jobs(refs_path: str, out: str):
    flucut_refs = load_flucut_refs(refs_path)
    for row, s in load_summaries():
        posthoc_dir = row["posthoc_dir"]
        inputs = s["inputs"]
        # the files flucut-posthoc read, in the sample's flucut directory
        flucut_reads = os.path.join(row["flucut_dir"],
                                    os.path.basename(inputs["flucut_reads"]))
        f_summary = os.path.join(row["flucut_dir"], "flucut_summary.json")
        with open(f_summary) as handle:
            window = json.load(handle)["settings"]["terminal_window"]
        yield (row["sample_id"], posthoc_dir, flucut_reads,
               flucut_refs[inputs["references"]], window, out)


def main(args: list[str]) -> None:
    threads = 1
    if args[:1] == ["-j"]:
        threads, args = int(args[1]), args[2:]
    if len(args) != 2:
        sys.exit(__doc__)
    refs_path, out = args
    os.makedirs(out, exist_ok=True)
    checks = []
    with Pool(threads) as pool:
        for sid, bad in pool.imap(sample_tables, list(jobs(refs_path, out))):
            checks.append((sid, bad))
            print(f"{sid}: done", flush=True)
    keys = ["flucut ends located", "flucut call not that of its distance",
            "mapping ends with a primer",
            "mapping call not that of its distance"]
    with open(os.path.join(out, "consistency.tsv"), "w") as handle:
        handle.write("sample_id\t" + "\t".join(k.replace(" ", "_")
                                               for k in keys) + "\n")
        for sid, bad in sorted(checks):
            handle.write(sid + "\t" + "\t".join(str(bad[k]) for k in keys)
                         + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
