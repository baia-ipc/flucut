"""The consensus of an IRMA run corrected by the classes of its reads
(correction_rule.py has the rule), the classes taken from the
classification of amplicon-classifier.

Writes, in <outdir>/<run>_corrected/ (the IRMA run is not changed):

  amended_consensus/<run>_<n>.fa   the corrected consensus of segment n
  A_<gene>*.fasta                  the same under IRMA's name, so that a
                                   reader of IRMA runs reads it
  corrections.tsv                  one line per column changed or flagged
  segments.tsv                     per segment: the DI region, the
                                   columns changed and flagged
  correction.json                  the settings and the counts

With --dry-run only the three tables are written.
"""

import csv
import json
import os
import re
import shutil
from collections import Counter
from dataclasses import dataclass

import pysam
from loguru import logger

from amplicon_classifier.origins import MEASURED_ORIGIN
from amplicon_classifier.outputs import load_classified
from amplicon_classifier.references import GENES
from amplicon_classifier.seqio import read_fasta, write_fasta
from amplicon_classifier.table import read_table

from . import __version__
from . import correction_rule as rule
from .align import columns
from .irma import IRMA_GENES, read_amended

# the origin of a class of the mapping, as a class of the correction
CLASSES = {"full": "full", "del": "di", "int": "rest", "oth": "rest"}
_PART = re.compile(r"^(.*)_(\d+)$")
SEGMENT_FIELDS = ["gene", "name", "length", "region_end_left",
                  "region_start_right", "columns_in_region",
                  "fewer_full_reads", "changed", "flagged",
                  "insertions_changed", "n_before", "n_after"]
COLUMN_FIELDS = ["gene", "column", "plain", "consensus", "corrected",
                 "majority_di", "majority_full", "di_depth", "full_depth",
                 "alleles_di", "alleles_full", "decision", "reason"]


@dataclass
class Config:
    classifier: str
    outdir: str
    irma: str
    flucut_reads: str | None = None
    min_full: int = rule.MIN_FULL
    dry_run: bool = False
    gap_is_di: bool = False      # an alternative rule, for comparison
    command: str = ""


class ReadClasses:
    """The class (full, di, rest) of each read IRMA aligned to a segment,
    by the name IRMA gives it: a read, a part of a read flucut split
    (<read>_<k>, the k-th amplicon of the read), a flank of a read flucut
    cut at its junction (<read>_j<k>). A read written whole that holds
    several amplicons takes the class of its amplicon on that segment
    (a 5' terminal read joined to a short fragment is a 5' terminal read
    there); with none or several there, it is "rest"."""

    def __init__(self, reads_table: str, genes: dict[str, str]):
        self.layout: dict[str, list[tuple[str, str] | None]] = {}
        self.unmapped: set[str] = set()
        for read in read_table(reads_table):
            if read.unmapped:
                self.unmapped.add(read.name)
                continue
            self.layout[read.name] = [
                (genes[u.reference], CLASSES[MEASURED_ORIGIN[u.category]])
                if u else None for u in read.layout]
        self.unknown = 0

    def of(self, name: str, gene: str) -> str:
        piece = rule.piece(name)
        if piece:
            name = piece[0]
        layout = self.layout.get(name)
        if layout is None:
            part = _PART.match(name)
            if part and part.group(1) in self.layout:
                layout = self.layout[part.group(1)]
                k = int(part.group(2))
                found = layout[k - 1] if k <= len(layout) else None
                return found[1] if found and found[0] == gene else "rest"
            if name not in self.unmapped:
                self.unknown += 1
            return "rest"
        here = [unit[1] for unit in layout if unit and unit[0] == gene]
        if piece and "di" in here:
            return "di"
        return here[0] if len(here) == 1 else "rest"

    def on(self, gene: str):
        """The class of a read by its name, on the segment `gene`."""
        return lambda name: self.of(name, gene)


def _amended_at(plain: str, amended: str) -> dict[int, str]:
    """Plain position -> amended character (the two are aligned if their
    lengths differ)."""
    if len(plain) == len(amended):
        return {i + 1: c for i, c in enumerate(amended)}
    return {j: x for _, j, x, _ in columns(amended, plain) if j is not None}


def _reason(row: dict, min_full: int) -> str:
    di, full = row["majority_di"] or "none", row["majority_full"] or "none"
    if row["decision"] == "changed":
        return (f"DI reads call {di}, 5' terminal reads {full}; "
                f"{row['full_depth']} 5' terminal reads (>= {min_full})")
    if row["decision"] == "insertion changed":
        return (f"5' terminal reads insert {row['corrected'][1:]}, DI reads "
                f"{row['consensus'][1:] or 'nothing'}")
    return (f"DI reads call {di}, 5' terminal reads {full}; only "
            f"{row['full_depth']} 5' terminal reads (< {min_full}): the "
            f"consensus rests on DI reads")


def _segment(run_path: str, n: int, classes, gapped, config, stem, out):
    files = sorted(f for f in os.listdir(run_path)
                   if f.startswith(f"A_{IRMA_GENES[n]}")
                   and f.endswith(".fasta"))
    amended = read_amended(run_path).get(GENES[n])
    if not files or amended is None:
        return None
    name = files[0][:-len(".fasta")]
    bam_path = os.path.join(run_path, name + ".bam")
    if not os.path.exists(bam_path):
        return None
    plain = read_fasta(os.path.join(run_path, files[0]))[0][2]
    bam = pysam.AlignmentFile(bam_path)
    counts, left, right = rule.count(bam, bam.references[0], len(plain),
                                     classes.on(GENES[n]), gapped,
                                     config.gap_is_di)
    region = rule.junction_region(left, right, len(plain))
    inside = [i for i in range(len(plain))
              if region and (i <= region[0] or i >= region[1])]
    chars, rows = rule.correct(plain, _amended_at(plain, amended),
                               counts["di"], counts["full"], region,
                               config.min_full)
    seq = "".join(chars).replace("-", "")
    gene = GENES[n]
    if not config.dry_run:
        write_fasta(os.path.join(out, "amended_consensus", f"{stem}_{n}.fa"),
                    [(f"{stem}_{n}", seq)])
        write_fasta(os.path.join(out, files[0]), [(name, seq)])
    d_full = counts["full"].depth()
    for row in rows:
        row["gene"] = gene
        row["reason"] = _reason(row, config.min_full)
    return ({"gene": gene, "name": name, "length": len(plain),
             "region_end_left": region[0] + 1 if region else "",
             "region_start_right": region[1] + 1 if region else "",
             "columns_in_region": len(inside),
             "fewer_full_reads": sum(d_full[i] < config.min_full
                                     for i in inside),
             "changed": sum(r["decision"] == "changed" for r in rows),
             "flagged": sum(r["decision"].startswith("flagged")
                            for r in rows),
             "insertions_changed": sum(r["decision"] == "insertion changed"
                                       for r in rows),
             "n_before": amended.count("N"), "n_after": seq.count("N")},
            rows)


def _write_table(path: str, fields: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _gapped_counts(gapped: Counter, classes: ReadClasses,
                   flucut_reads: str | None) -> dict:
    """The reads IRMA aligns with a gap of LONG_GAP bases or more: by
    their class, and those flucut placed on no segment."""
    out = {"reads": len(gapped),
           "by_class": dict(Counter(cls for _, cls in gapped))}
    if flucut_reads:
        from predictions_eval.flucut_names import CT_UNPLACED
        from predictions_eval.flucut_tags import read_categories
        categories = read_categories(flucut_reads)
        out["placed_on_no_segment"] = sum(
            categories.get(n) in CT_UNPLACED for n, _ in gapped)
    return out


def run(config: Config) -> dict:
    """Correct the consensus of one IRMA run; returns the settings and
    counts written to correction.json."""
    classified = load_classified(config.classifier)
    run_path = config.irma.rstrip("/")
    stem = os.path.basename(run_path) + "_corrected"
    out = os.path.join(config.outdir, stem)
    part = out + ".part"
    shutil.rmtree(part, ignore_errors=True)
    os.makedirs(os.path.join(part, "amended_consensus"))
    logger.info("reading the classes of the reads")
    classes = ReadClasses(classified.reads_table,
                          {r.name: r.gene for r in classified.references})
    gapped: Counter = Counter()
    segments, rows = [], []
    for n in sorted(GENES):
        found = _segment(run_path, n, classes, gapped, config, stem, part)
        if found:
            segments.append(found[0])
            rows += found[1]
    _write_table(os.path.join(part, "segments.tsv"), SEGMENT_FIELDS,
                 segments)
    _write_table(os.path.join(part, "corrections.tsv"), COLUMN_FIELDS, rows)
    if config.dry_run:
        shutil.rmtree(os.path.join(part, "amended_consensus"))
    result = {
        "program": "irma-before-after correct", "version": __version__,
        "command": config.command, "irma": run_path,
        "classifier": os.path.abspath(config.classifier),
        "dry_run": config.dry_run,
        "settings": {"min_full": config.min_full,
                     "min_code": rule.MIN_CODE, "min_ambig": rule.MIN_AMBIG,
                     "min_cuts": rule.MIN_CUTS, "cut_bin": rule.CUT_BIN,
                     "long_gap": rule.LONG_GAP, "del_t": rule.DEL_T,
                     "ins_t": rule.INS_T,
                     "min_deletion": classified.summary["settings"][
                         "min_deletion"],
                     "gap_is_di": config.gap_is_di},
        "changed": sum(s["changed"] for s in segments),
        "flagged": sum(s["flagged"] for s in segments),
        "insertions_changed": sum(s["insertions_changed"]
                                  for s in segments),
        "reads_not_classified": classes.unknown,
        "gapped_reads": _gapped_counts(gapped, classes, config.flucut_reads)}
    with open(os.path.join(part, "correction.json"), "w") as handle:
        json.dump(result, handle, indent=1)
    shutil.rmtree(out, ignore_errors=True)
    os.rename(part, out)
    logger.info(f"{result['changed']} columns changed, {result['flagged']} "
                f"flagged: {out}")
    return result
