"""The consensus of two IRMA runs of one sample compared over all eight
segments, position by position: what changed, what it does to the
protein, whether it lies on one of flucut's markers, and, for the
trimming pair, whether trimming corrected the position or cost it.

A pair of IRMA runs is given as name=before,after, or as
name=before,after,differences.tsv to take the changed positions from a
comparison made elsewhere instead of comparing the two runs here. For a
pair compared here the reads of its first run (the untrimmed one) say
what caused each change; the marker reads are written for the pair named
trimming. The codons are read
on the coding sequence of the reference amplicon-classifier chose for
each segment (its classifier_summary.json; for paired reads, which it
does not handle, the references choose-references chose), and numbered
on the record of the numbering set closest to it (numbering.py), if a set
is given.

Writes to <outdir>:
    changes.tsv       one row per changed position (classes base_changed
                      and mixed_changed, consensus_pairs.py)
    segments.tsv      per pair and segment: lengths and counts by class
    markers.tsv       per pair and marker: its value before and after
    marker_reads.tsv  per run and residue marker: the residues the reads
                      carry (trimming pair)
"""

import csv
import os

import pandas as pd
from loguru import logger

from sample_runner import coding
from sample_runner import consensus_pairs as cp
from sample_runner import markers as mk
from sample_runner import marker_reads as mr
from sample_runner.numbering import NumberingSet
from sample_runner.consensus_rows import Side, position_row

LISTED = ("base_changed", "mixed_changed")
CLASSES = ["base_changed", "mixed_changed", "low_depth", "segment_end",
           "long_gap", "plain_only"]


KINDS = {"substitution": "base_changed", "indel": "base_changed",
         "ambiguity_appeared": "mixed_changed",
         "ambiguity_gone": "mixed_changed",
         "ambiguity_changed": "mixed_changed"}


def rows_of(path: str, segment: int) -> list[dict]:
    """The changed positions of one segment, as a comparison made
    elsewhere (the study of the deletion reads) classified them: its
    rows of the classes majority (another base is called) and threshold
    (the mixed-base call changed), which this study does not compute
    again."""
    out = []
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row["segment"]) != segment or \
                    row["class"] not in ("majority", "threshold") or \
                    row["kind"] not in KINDS:
                continue
            out.append({
                "pos_a": int(row["pos_a"]) if row["pos_a"] else None,
                "pos_b": int(row["pos_b"]) if row["pos_b"] else None,
                "near_a": row["near_a"], "near_b": row["near_b"],
                "plain_a": row["plain_a"], "plain_b": row["plain_b"],
                "amended_a": row["amended_a"], "amended_b": row["amended_b"],
                "kind": row["kind"], "class": KINDS[row["kind"]],
                "column": int(row["near_a"] or 0)})
    return out


def compare_pair(pair: str, run_a: cp.IrmaRun, run_b: cp.IrmaRun,
                 table: list[dict], primers: dict, references: dict,
                 comparison: str = "", long_indel: int = cp.LONG_INDEL
                 ) -> tuple[list, list, list]:
    """Rows of changes.tsv, segments.tsv and markers.tsv for one pair."""
    changes, segments, marks = [], [], []
    for n in cp.GENES:
        reference = references.get(n)
        a = Side(run_a, n, table, reference)
        b = Side(run_b, n, table, reference)
        seg = {"pair": pair, "segment": n, "gene": a.gene,
               "reference": reference.name if reference else "",
               "numbered_on": reference.numbered_on if reference else "",
               "irma_before": a.name or "", "irma_after": b.name or "",
               "length_before": len(a.plain), "length_after": len(b.plain)}
        if not a.plain or not b.plain or not a.amended or not b.amended:
            segments.append(seg | {"status": "not assembled in both runs"})
        elif a.name != b.name:
            segments.append(seg | {"status": "other reference assembled"})
        elif comparison:
            diffs = rows_of(comparison, n)
            for d in diffs:
                changes.append({"pair": pair} | position_row(
                    d, a, b, n, diffs, primers, reads=False))
            counts = {c: sum(d["class"] == c for d in diffs)
                      for c in CLASSES}
            counts["substitutions"] = sum(d["kind"] == "substitution"
                                          for d in diffs)
            segments.append(seg | {"status": "compared elsewhere",
                                   "comparison": comparison} | counts)
        else:
            diffs = cp.compare_segment(a.plain, "".join(
                a.amended[i] for i in sorted(a.amended)), b.plain, "".join(
                b.amended[i] for i in sorted(b.amended)), long_indel)
            for d in diffs:
                d["class"] = cp.classify(
                    d, a.at(d["pos_a"]).get("agree") if d["pos_a"] else None,
                    b.at(d["pos_b"]).get("agree") if d["pos_b"] else None)
            for d in diffs:
                if d["class"] in LISTED:
                    changes.append({"pair": pair} | position_row(
                        d, a, b, n, diffs, primers,
                        reads=True))
            counts = {c: sum(d["class"] == c for d in diffs)
                      for c in CLASSES}
            counts["substitutions"] = sum(
                d["class"] == "base_changed" and d["kind"] == "substitution"
                for d in diffs)
            segments.append(seg | {"status": "compared"} | counts)
        for m in table:
            if int(m["segment"]) != n:
                continue
            fa, fb = a.markers.get(m["marker"]), b.markers.get(m["marker"])
            anchors = (a.anchors.get(m["marker"]),
                       b.anchors.get(m["marker"]))
            marks.append({"pair": pair} | marker_row(m, fa, fb, anchors,
                                                     changes, n))
    return changes, segments, marks


def marker_row(m: dict, fa, fb, anchors: tuple, changes: list[dict],
               n: int) -> dict:
    def fields(side, f, anchor):
        if f is None:
            return {f"status_{side}": "segment not assembled",
                    f"value_{side}": "", f"attention_{side}": "",
                    f"region_{side}": "", f"anchor_{side}": ""}
        return {f"status_{side}": f.status, f"value_{side}": f.value,
                f"attention_{side}": mk.attention(m, f.value),
                f"region_{side}": f"{f.start + 1}-{f.end}"
                if f.start is not None and f.end is not None else "",
                f"anchor_{side}": "yes" if anchor else "no"}
    row = {"marker": m["marker"], "segment": n}
    row |= fields("before", fa, anchors[0]) | fields("after", fb, anchors[1])
    row["value_changed"] = "yes" if row["value_before"] != \
        row["value_after"] else "no"
    row["anchor_changed"] = "yes" if row["anchor_before"] != \
        row["anchor_after"] else "no"
    row["attention_changed"] = "yes" if row["attention_before"] != \
        row["attention_after"] else "no"
    row["changed_positions"] = sum(
        c["segment"] == n and m["marker"] in c["markers"].split(",")
        for c in changes)
    return row


def marker_read_rows(run_a: cp.IrmaRun, run_b: cp.IrmaRun,
                     table: list[dict], references: dict) -> list[dict]:
    rows = []
    for label, run in [("before", run_a), ("after", run_b)]:
        for m in table:
            if m["kind"] not in ("residues", "cleavage"):
                continue
            n = int(m["segment"])
            side = Side(run, n, [m], references.get(n))
            f = side.markers.get(m["marker"])
            row = {"run": label, "marker": m["marker"]}
            if f is None or f.start is None or side.bam is None:
                rows.append(row | {"reads": "", "values": "",
                                   "share_attention": "",
                                   "status": f.status if f else
                                   "segment not assembled"})
                continue
            counts = mr.window_values(side.bam, side.name, f.start, f.end)
            rows.append(row | mr.summary(counts, str(m["attention"] or ""))
                        | {"status": "ok"})
    return rows


def consensus_changes(outdir: str, pairs: list[str], sample: str,
                      classifier: str, repo: str, commit: str,
                      numbering: str = "", chosen: str = "",
                      long_indel: int = cp.LONG_INDEL) -> None:
    table = mk.load_table(repo, commit)
    primers = mk.load_primers(repo, commit)
    references = {}
    if classifier or chosen:
        path, names, sites = coding.chosen_references(classifier) \
            if classifier else coding.chosen_from_choice(chosen)
        references = coding.load_references(
            path, names, sites, table,
            NumberingSet(numbering) if numbering else None)
        missing = sorted(set(cp.GENES) - set(references))
        if missing:
            logger.warning(f"{sample}: no reference for the segments "
                           f"{missing}: their residues are not counted")
    os.makedirs(outdir, exist_ok=True)
    changes, segments, marks, reads = [], [], [], []
    for item in pairs:
        name, _, paths = item.partition("=")
        parts = paths.split(",")
        comparison = parts[2] if len(parts) > 2 else ""
        before, after = (cp.IrmaRun(p) for p in parts[:2])
        if comparison and not os.path.exists(comparison):
            logger.warning(f"{sample} {name}: no comparison at "
                           f"{comparison}")
            segments.append({"pair": name, "status": "comparison missing"})
            continue
        if not before.exists() or not after.exists():
            logger.warning(f"{sample} {name}: an IRMA run is missing")
            segments.append({"pair": name, "status": "IRMA run missing"})
            continue
        logger.info(f"{sample} {name}: {before.path} -> {after.path}")
        c, s, m = compare_pair(name, before, after, table, primers,
                               references, comparison, long_indel)
        changes += c
        segments += s
        marks += m
        if name == "trimming":
            reads = marker_read_rows(before, after, table, references)
    for rows, fname in [(changes, "changes"), (segments, "segments"),
                        (marks, "markers"), (reads, "marker_reads")]:
        df = pd.DataFrame(rows)
        df.insert(0, "sample_id", sample)
        df.to_csv(os.path.join(outdir, f"{fname}.tsv.part"), sep="\t",
                  index=False)
    # segments.tsv last: its presence marks the step as done
    for fname in ["changes", "markers", "marker_reads", "segments"]:
        os.replace(os.path.join(outdir, f"{fname}.tsv.part"),
                   os.path.join(outdir, f"{fname}.tsv"))
