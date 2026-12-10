"""Outcome of a sample at the primed residue, and confidence intervals.

The residue the template carries (`true`) is expected in every sample.
The primer writes another residue (`primed`) over it where it primes
inside the gene: an *artefact* sample is one whose sheet reports the
primed residue, a *control* one reports the true residue. The
outcomes compare the call of the amended consensus of IRMA without and
with flucut (X is the primed residue, T the true one):

  fixed               artefact sample: X without flucut, T with flucut;
                      a mixed call T/X without flucut counts as X (the
                      artefact is in part of the reads)
  still wrong         artefact sample: X with flucut
  unchanged correct   T without and with flucut: a control, or an
                      artefact sample in which this run does not
                      reproduce the artefact
  broken control      control: T without flucut, not T with flucut
  broken              artefact sample: T without flucut, X with flucut
  needs review        mixed call with flucut, another amino acid, a
                      mixed call without flucut not followed by T or X
                      with flucut, or isolates of this barcode disagree
                      on the role
  artefact removed, no call
                      artefact sample: X without flucut; with flucut,
                      IRMA masks the site (too few reads agree on a
                      base), but the reads at the site are T: at least
                      `min_fraction_true` T, under `max_fraction_primed`
                      X, at least `min_reads_at_site` reads
  artefact masked (low qual)
                      artefact sample: X without flucut; with flucut most
                      reads at the site are T, some X reads remain and
                      IRMA masks the site: on reads of low quality
                      (median under `low_read_quality`) flucut does not
                      find the primer of some artefact reads
  no call (low depth) no call without flucut, on a thin gene (median
                      depth under `low_depth`): too few reads to judge
  failed              no call with flucut or without (no assembly, site
                      not covered, pipeline error), not explained by a
                      low depth

The thresholds are the `thresholds` of the settings.
"""

from dataclasses import dataclass

from Bio.Data.IUPACData import ambiguous_dna_values
from scipy.stats import beta

OUTCOMES = ["fixed", "still wrong",
            "unchanged correct", "broken control", "broken",
            "needs review", "artefact removed, no call",
            "artefact masked (low qual)", "no call (low depth)",
            "failed"]

# colours of the outcomes in tables and plots: checked for colour-blind
# separation; always shown with the outcome written next to them
COLOURS = {"fixed": "#008300", "unchanged correct": "#1baf7a",
           "still wrong": "#eb6834",
           "broken control": "#6250d6", "broken": "#6250d6",
           "needs review": "#eda100",
           "artefact removed, no call": "#86c286",
           "artefact masked (low qual)": "#c2d98a",
           "no call (low depth)": "#b8b6ae", "failed": "#8c8c88"}
# flucut's read classes (as in flucut's report)
# the colours of flucut's reports (src/reports/html/html-report-style.html)
CLASS_COLOURS = {"full": "#2a78d6", "terminal_5p": "#2a78d6",
                 "internal": "#d55181",
                 "internal_5p": "#d55181", "internal_3p": "#eba1c0",
                 "deletion": "#6250d6", "no_primer": "#8a8983",
                 "fragment": "#b9b8b2", "unplaced_amplicon": "#9a7b4f",
                 "unplaced_fragment": "#6f8796", "other": "#9a9a95"}


@dataclass
class Rules:
  """The residues of the site and the thresholds of the outcomes.
  <codons>: (the template's codon, the primer's codon)."""
  true: str
  primed: str
  codons: tuple
  min_depth_at_site: int
  low_depth: int
  low_read_quality: float
  min_reads_at_site: int
  min_fraction_true: float
  max_fraction_primed: float

  @classmethod
  def from_settings(cls, residues, codons, thresholds):
    t = thresholds
    return cls(*residues, tuple(codons), t["min_depth_at_site"],
               t["low_depth"], t["low_read_quality"],
               t["min_reads_at_site"], t["min_fraction_true"],
               t["max_fraction_primed"])

  @property
  def mixed(self):
    return f"{self.true}/{self.primed}"

  def aa_colours(self):
    """the colours of the two residues and of the mixed call"""
    return {self.true: "#2a78d6", self.primed: "#eb6834",
            self.mixed: "#eda100"}

  def figure_labels(self):
    """the outcomes in the legends of the figures: the codon at the
    site with its amino acid, without flucut -> with flucut (X: no
    call, the codon is masked with N)"""
    t, p = self.codons
    T, P = f"{t} ({self.true})", f"{p} ({self.primed})"
    M = f"{mixed_codon(t, p)} ({self.true} or {self.primed})"
    return {
      "fixed": f"fixed: {P} or {M} → {T}",
      "still wrong": f"still wrong: → {P}",
      "unchanged correct": f"unchanged: {T} → {T}",
      "broken control": f"broken control: {T} → not {T}",
      "broken": f"broken: {T} → {P}",
      "needs review": "needs review",
      "artefact removed, no call": f"artefact removed, site masked: "
                                   f"{P} → X",
      "artefact masked (low qual)": f"low read quality: {P} → X",
      "no call (low depth)": "low depth: X → X",
      "failed": "failed: → X"}

  def removed_in_reads(self, reads):
    """Whether the reads at the site with flucut carry the true
    residue: <reads> has reads_at_codon and the fraction of each
    residue."""
    if not reads:
      return False
    try:
      return reads["reads_at_codon"] >= self.min_reads_at_site and \
          reads[f"fraction_{self.true}"] >= self.min_fraction_true and \
          reads[f"fraction_{self.primed}"] < self.max_fraction_primed
    except (KeyError, TypeError):
      return False

  def outcome(self, role, before, after, reads_after=None,
              primed_before=None):
    """Outcome and a short reason, from the role and the amino acid
    called without (before) and with (after) flucut; <reads_after>: the
    reads at the site with flucut (see removed_in_reads);
    <primed_before>: the share of reads with the primed residue at the
    site without flucut."""
    T, P = self.true, self.primed
    mixed = ""
    if before == self.mixed and after in (T, P):
      # the artefact is in part of the reads: as a primed call
      before = P
      mixed = f"mixed {self.mixed} without flucut" + (
          f" ({primed_before:.0%} {P})" if primed_before is not None
          else "")
    if role not in ("artefact", "control"):
      return "needs review", f"isolates of this barcode disagree on " \
                             f"the role ({P} and {T} in the sheet)"
    if role == "artefact" and before == P and not after and \
        self.removed_in_reads(reads_after):
      r = reads_after
      return "artefact removed, no call", \
          f"with flucut {r[f'fraction_{T}']:.0%} of " \
          f"{int(r['reads_at_codon'])} reads at the site are {T}, " \
          f"{r[f'fraction_{P}']:.0%} {P}; IRMA masks the site: too " \
          f"few reads agree on a base"
    if not after or not before:
      which = " and ".join(w for w, aa in [("without flucut", before),
                                           ("with flucut", after)]
                           if not aa)
      return "failed", f"no call {which}"
    for label, aa in [("without", before), ("with", after)]:
      if aa not in (T, P):
        return "needs review", f"call {aa} {label} flucut"
    result, reason = self._by_calls(role, before, after)
    return result, "; ".join(r for r in (mixed, reason) if r)

  def _by_calls(self, role, before, after):
    """Outcome from two calls, each the true or the primed residue."""
    T, P = self.true, self.primed
    if role == "artefact":
      return {(P, T): ("fixed", ""),
              (P, P): ("still wrong", ""),
              (T, T): ("unchanged correct",
                       "artefact not reproduced by this run"),
              (T, P): ("broken", f"flucut turned {T} into {P}")
              }[(before, after)]
    with_artefact = "control with the artefact in this run"
    return {(T, T): ("unchanged correct", ""),
            (T, P): ("broken control", f"flucut turned {T} into {P}"),
            (P, T): ("fixed", with_artefact),
            (P, P): ("still wrong", with_artefact)}[(before, after)]


def mixed_codon(a, b):
  """The IUPAC codon of two codons: AAA and ATA give AWA."""
  letters = {"".join(sorted(v)): k for k, v in ambiguous_dna_values.items()}
  return "".join(letters["".join(sorted({x, y}))] for x, y in zip(a, b))


def clopper_pearson(k, n, level=0.95):
  """Exact binomial confidence interval of k successes out of n."""
  if n == 0:
    return float("nan"), float("nan")
  a = (1 - level) / 2
  low = 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)
  high = 1.0 if k == n else beta.ppf(1 - a, k + 1, n - k)
  return float(low), float(high)
