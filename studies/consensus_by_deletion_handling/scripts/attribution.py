"""Why a position of the consensus differs between arm A and arm B.

For a differing column, the depth and the allele counts of both IRMA
runs (tables/), the minority fraction against MIN_AMBIG, the bases of
the reads that arm B leaves out (mapped to the consensus of A), and the
distance to the closest deletion junction. Then one class:

  coverage       fewer than MIN_CONS_SUPPORT reads agree with the base in
                 A or in B (a base becomes N, or an indel or majority base
                 rests on a handful of reads); depth_b_below_min tells
                 whether the depth itself is below it, or the agreeing
                 reads only (a minority allele takes the rest)
  threshold      an ambiguity code appears, disappears or changes: an
                 allele crosses MIN_AMBIG, or IRMA calls it as a variant
                 in one run only (the code stands for the called variants
                 at MIN_AMBIG or above); whether the minority fraction
                 moved more than sampling noise allows is in
                 shift_beyond_noise (correct_shifts, below)
  breakpoint     within BREAKPOINT bases of a deletion junction, and
                 either the deletion reads carry (as their most frequent
                 base) a base called in neither arm,
                 or the minority allele that IRMA counted in the left-out
                 reads (A minus B) is at most half as frequent among the
                 deletion reads mapped with minimap2 and the kept and
                 left-out reads differ there (shift_test, p < JUNCTION_P):
                 in both cases the bases come from aligning a read across
                 its junction
  subtype        the two arms assembled the segment on different IRMA
                 references (e.g. NA N1 in A, N2 in B): the reads left out
                 decided which subtype IRMA chose; every column of the
                 segment gets this class (classify_other_reference)
  di_assembled   a long indel (compare.py), wherever it lies, with at
                 least LONG_INDEL of its columns supported in both arms:
                 the consensus of one arm (A) follows the internal
                 deletion of the DI genomes, IRMA assembled the DI genome
  majority       the called base changes (in the amended or in the plain
                 consensus), or a base is inserted or deleted, with enough
                 reads on both sides: the majority of the kept reads is
                 not that of all reads
  end_extended   one consensus has bases at a segment end that the other
                 lacks, and at least MIN_CONS_SUPPORT reads agree with
                 them (kind length): IRMA extended that run's consensus
                 further at the end of the segment
Every kind of difference falls in one of these classes.

The minority fraction is that of IRMA (allAlleles.txt: count / Total,
Total including deletions), which is what MIN_AMBIG is compared with.

Minority-allele shifts. At every differing column, shift_test() asks
with Fisher's exact test whether the minority allele is as frequent
among the kept reads as among the left-out reads; attribute() writes
its p-value (shift_p). Whether the shift is beyond sampling noise is
decided over many positions at once, so it is not part of the
comparison of one sample: correct_shifts() takes the table of all
samples of an arm, corrects the p-values of one family of positions by
Benjamini-Hochberg and calls a shift beyond noise at q < NOISE_Q. The
family (shift_family) is every single-base allele difference of the
arm: the substitutions of class majority and the mixed-base calls that
change (class threshold). Each arm (B, C, D) is its own family.

The breakpoint rule uses the p-value of its own position, uncorrected
(p < JUNCTION_P): it decides the class of one position, and the family
of the correction is defined by the classes.
"""

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

MIN_CONS_SUPPORT = 50
MIN_AMBIG = 0.20
BREAKPOINT = 20   # bases; the junction clusters are rounded to 10
JUNCTION_P = 0.01  # breakpoint rule: kept and left-out reads differ
NOISE_Q = 0.01    # Benjamini-Hochberg q of a shift beyond noise
MIN_DI_READS = 20  # deletion reads needed to name the base they carry
LONG_INDEL = 20   # see compare.py

BASES = "ACGT"


def allele_counts(alleles, pos):
  """The counts of A, C, G, T at pos (0 where not listed)."""
  d = alleles.get(pos, {}) if pos is not None else {}
  return {b: d.get(b, 0) for b in BASES}


def minority(counts, major, total):
  """The most frequent allele other than major, its count, its fraction
  of total."""
  others = sorted(((n, b) for b, n in counts.items() if b != major),
                  reverse=True)
  n, b = others[0]
  return b, n, (n / total if total else 0.0)


def shift_test(kept, removed, allele):
  """Fisher test: is the fraction of allele among the kept reads (arm B)
  different from that among the left-out reads (all reads of A minus
  the kept ones)? A shift of the minority fraction from A to B beyond
  sampling noise requires that the two differ."""
  k = kept.get(allele, 0)
  kt = sum(kept.values())
  r = max(0, removed.get(allele, 0))
  rt = max(0, sum(removed.values()))
  if kt == 0 or rt == 0:
    return None
  return fisher_exact([[k, kt - k], [r, rt - r]])[1]


def removed_reads(counts, pos):
  """Bases of the left-out reads at pos (arm A coordinates): class ->
  {A, C, G, T}."""
  out = {}
  for cls in ("deletion", "internal", "other"):
    out[cls] = counts.get((pos, cls), {b: 0 for b in BASES})
  return out


def attribute(row, cov_a, cov_b, al_a, al_b, var_a, var_b, removed, junc):
  """Add the attribution fields to a difference row (dict)."""
  # at a gap, the closest position of that run
  pa = row["pos_a"] if row["pos_a"] is not None else row["near_a"]
  pb = row["pos_b"] if row["pos_b"] is not None else row["near_b"]
  ca, cb = cov_a.get(pa), cov_b.get(pb)
  row["depth_a"] = ca[0] if ca else 0
  row["support_a"] = ca[2] if ca else 0
  row["depth_b"] = cb[0] if cb else 0
  row["support_b"] = cb[2] if cb else 0
  row["quality_b"] = round(cb[4], 1) if cb else ""
  ka, kb = allele_counts(al_a, pa), allele_counts(al_b, pb)
  row["alleles_a"] = _fmt(ka)
  row["alleles_b"] = _fmt(kb)
  major_a = ca[1] if ca else max(ka, key=ka.get)
  ta = al_a.get(pa, {}).get("total", 0)
  tb = al_b.get(pb, {}).get("total", 0)
  ma, na, fa = minority(ka, major_a, ta)
  mb, nb, fb = minority(kb, major_a, tb)
  row["minority_allele"] = ma
  row["minority_a"] = round(fa, 4)
  row["minority_b"] = round(fb, 4)
  # the alleles at MIN_AMBIG or above (the majority included): an
  # ambiguity code stands for this set
  row["mixed_a"] = "".join(b for b in BASES if ta and ka[b] / ta >= MIN_AMBIG)
  row["mixed_b"] = "".join(b for b in BASES if tb and kb[b] / tb >= MIN_AMBIG)
  row["crosses_min_ambig"] = row["mixed_a"] != row["mixed_b"]
  row["variant_called_a"] = pa in var_a
  row["variant_called_b"] = pb in var_b
  # the left-out reads: all reads of A minus the kept ones; IRMA does
  # not place every read the same way in both runs, so a count can
  # come out negative and is then taken as 0
  rem = {b: max(0, ka[b] - kb[b]) for b in BASES}
  p = shift_test(kb, rem, ma)
  row["shift_p"] = "" if p is None else f"{p:.6g}"
  rt = sum(rem.values())
  row["minority_left_out"] = round(rem[ma] / rt, 4) if rt else ""
  row["left_out_differs"] = p is not None and p < JUNCTION_P
  rr = removed_reads(removed, pa)
  for cls, c in rr.items():
    row[f"{cls}_reads"] = _fmt(c)
  di = rr["deletion"]
  row["deletion_reads_allele"] = (max(di, key=di.get)
                                  if sum(di.values()) >= MIN_DI_READS
                                  else "")
  dt = sum(di.values())
  row["minority_deletion_reads"] = round(di[ma] / dt, 4) if dt else ""
  row["majority_b"] = max(kb, key=kb.get) if sum(kb.values()) else ""
  row["depth_b_below_min"] = row["depth_b"] < MIN_CONS_SUPPORT
  d, reads = (None, 0)
  if pa is not None:
    d, reads = junc(pa)
  row["junction_distance"] = "" if d is None else d
  row["junction_reads"] = reads
  row["class"] = classify(row, d)
  return row


def classify(row, dist):
  k = row["kind"]
  near = dist is not None and dist <= BREAKPOINT
  # fewer reads than MIN_CONS_SUPPORT agree with the base on one side:
  # that side is (or would be) masked with N in the amended consensus
  weak = (row["support_a"] < MIN_CONS_SUPPORT
          or row["support_b"] < MIN_CONS_SUPPORT
          or "N" in (row["amended_a"], row["amended_b"]))
  if weak:
    return "coverage"
  if k == "long_indel":
    return "di_assembled"
  if near and _across_junction(row):
    return "breakpoint"
  if k.startswith("ambiguity"):
    # the codes differ, so the alleles at MIN_AMBIG or above, or the
    # variants IRMA called among them, differ
    return "threshold"
  if k in ("substitution", "plain_only", "indel"):
    return "majority"
  if k == "length":
    return "end_extended"
  raise ValueError(f"no class for a difference of kind {k}")


def _across_junction(row):
  """Signs that the alleles at a position near a junction come from
  reads aligned across it (see the module documentation)."""
  if row["kind"] in ("indel", "length"):
    return True
  di = row["deletion_reads_allele"]
  if di and di != row["majority_b"] and di != row["plain_a"]:
    return True
  lo, dr = row["minority_left_out"], row["minority_deletion_reads"]
  return (row["left_out_differs"] and lo != "" and dr != ""
          and dr <= lo / 2)


def shift_family(diffs):
  """The positions over which the shift p-values are corrected: the
  single-base allele differences, i.e. the substitutions of class
  majority and the changed mixed-base calls (class threshold)."""
  return (((diffs["class"] == "majority") & (diffs.kind == "substitution"))
          | (diffs["class"] == "threshold"))


def bh_adjust(p):
  """Benjamini-Hochberg q-values of the p-values p (as R's
  p.adjust(p, "BH")); NaN stays NaN and is not counted."""
  p = np.asarray(p, dtype=float)
  q = np.full(p.shape, np.nan)
  ok = ~np.isnan(p)
  m = int(ok.sum())
  if m == 0:
    return q
  order = np.argsort(p[ok], kind="stable")[::-1]   # largest first
  ranked = p[ok][order] * m / np.arange(m, 0, -1)
  adj = np.minimum(1.0, np.minimum.accumulate(ranked))
  out = np.empty(m)
  out[order] = adj
  q[ok] = out
  return q


def correct_shifts(diffs):
  """Add shift_q and shift_beyond_noise to the table of all differing
  columns of an arm (all samples): the Benjamini-Hochberg q of shift_p
  over shift_family(), and q < NOISE_Q. Both are empty outside the
  family or where nothing was tested."""
  p = pd.to_numeric(diffs["shift_p"], errors="coerce").to_numpy()
  fam = shift_family(diffs).to_numpy() & ~np.isnan(p)
  q = np.full(len(p), np.nan)
  q[fam] = bh_adjust(p[fam])
  at = diffs.columns.get_loc("shift_p") + 1
  diffs.insert(at, "shift_q",
               [f"{v:.4g}" if f else "" for v, f in zip(q, fam)])
  diffs.insert(at + 1, "shift_beyond_noise",
               [bool(v < NOISE_Q) if f else "" for v, f in zip(q, fam)])
  return diffs


def classify_long_indels(rows):
  """One class for each long indel, as a whole: di_assembled if at least
  LONG_INDEL of its columns have enough agreeing reads in both arms,
  coverage otherwise."""
  runs = {}
  for r in rows:
    if r["kind"] == "long_indel":
      runs.setdefault(r["run_start"], []).append(r)
  for run in runs.values():
    supported = sum(r["class"] == "di_assembled" for r in run)
    cls = "di_assembled" if supported >= LONG_INDEL else "coverage"
    for r in run:
      r["class"] = cls


def classify_other_reference(rows, name_a, name_b):
  """All columns of a segment assembled on different references in the
  two arms (IRMA names such as A_NA_N1 and A_NA_N2) get class subtype:
  the positions of two subtypes do not correspond."""
  if name_a and name_b and name_a != name_b:
    for r in rows:
      r["class"] = "subtype"


def _fmt(c):
  return " ".join(f"{b}:{c[b]}" for b in BASES)
