"""Where the files of a run of the evaluation are, and the arms.

The output directory (the environment variable OUT, set by run.sh) holds:

  work/samples.tsv              the samples, with the folder of flucut's
                                outputs and of the IRMA run of each arm
                                and the other inputs of each (run.sh):
                                the dataset's where it gives them, else
                                those below
  results/samples/<sample>/     per sample:
    flucut_keep/                flucut --deletions keep --by-category:
                                the reads of each class
    flucut_cut/                 flucut --deletions cut: all reads, the
                                deletion reads written as their flanks
    irma_A ... irma_D           IRMA on the reads of each arm
    irma_E, irma_E-all          arm E, laid out as an IRMA run
    left_out_reads/             the reads arm B leaves out, mapped to
                                the consensus of A, and their base counts
    compare_B ... compare_D     each arm against A, column by column
  results/tables/               the tables over all samples
  results/figures/              the figures

The arms:

  A  all reads, the deletion reads whole
  B  the full templates only
  C  all reads, the deletion reads cut at their junctions
  D  all reads except the deletion reads
  E  the consensus of C corrected by read class (correct_consensus.py)

The code that compares an arm with A names the columns of that arm with
the letter b (depth_b, amended_b, ...); in the files of an arm the letter
is that of the arm (depth_c, ...): to_arm() and from_arm() rename the
columns of a table when it is written and read.
"""

import csv
import os
import re

ARMS = {
  "b": {"left_out": ("deletion", "internal", "other"),
        "reads": "full templates only"},
  "c": {"left_out": ("deletion",),
        "reads": "all reads, deletion reads cut at their junctions"},
  "d": {"left_out": ("deletion",),
        "reads": "all reads except the deletion reads"},
}
VARIANTS = {"full": "E", "all": "E-all"}

_B = re.compile(r"(?<=_)b(?=_|$)")


def out_dir():
  return os.environ["OUT"]


def tables_dir():
  return f"{out_dir()}/results/tables"


def figures_dir():
  return f"{out_dir()}/results/figures"


def sample_dir(sid):
  return f"{out_dir()}/results/samples/{sid}"


def samples():
  """The rows of work/samples.tsv, as dicts."""
  with open(f"{out_dir()}/work/samples.tsv") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def sample_row(sid):
  for r in samples():
    if r["sample_id"] == sid:
      return r
  raise SystemExit(f"not a sample of this run: {sid}")


def irma_dir(arm, sid, row=None):
  """The IRMA run of an arm (a, b, c, d) of a sample (work/samples.tsv:
  the dataset's, or the one this run made)."""
  return (row or sample_row(sid))[f"irma_{arm}"]


def flucut_dir(how, sid, row=None):
  """flucut's output of a sample: how is keep (the reads by class) or
  cut (the deletion reads cut at their junctions)."""
  return (row or sample_row(sid))[f"flucut_{how}"]


def corrected_dir(sid, variant="full"):
  """Arm E: the consensus of C corrected by read class, judged against
  the full templates (variant full) or against all reads that are not
  DI reads (all); laid out as an IRMA run (amended_consensus/,
  A_<gene>*.fasta) so that the readers of IRMA runs read it."""
  return f"{sample_dir(sid)}/irma_{VARIANTS[variant]}"


def comparison_dir(arm, sid):
  return f"{sample_dir(sid)}/compare_{arm.upper()}"


def irma_log(arm, sid, row=None):
  """The log of the IRMA run of an arm (with the measures of GNU time),
  or "" where none is known."""
  if arm == "a":
    return (row or sample_row(sid)).get("irma_a_log", "")
  return f"{out_dir()}/logs/irma/{sid}/{arm.upper()}.log"


def suffix(arm):
  """The suffix of the tables of an arm in results/tables."""
  return f"_{arm}"


def to_arm(name, arm):
  """A column name (or a status such as "missing in B") written for
  arm b, for the given arm."""
  if name == "missing in B":
    return f"missing in {arm.upper()}"
  return _B.sub(arm, name)


def from_arm(name, arm):
  """The reverse of to_arm()."""
  if name == f"missing in {arm.upper()}":
    return "missing in B"
  return re.sub(rf"(?<=_){arm}(?=_|$)", "b", name)


def read_arm_table(path, arm, empty_is_missing=True, **kwargs):
  """Read a table of an arm with pandas, its columns named as for B.
  The segment NA stays "NA"; an empty cell is missing (NaN) unless
  <empty_is_missing> is False (then it is "")."""
  from studylib.tables import read_frame
  t = read_frame(path, empty_is_missing, **kwargs)
  t = t.rename(columns=lambda c: from_arm(c, arm))
  if "status" in t:
    t["status"] = t.status.map(lambda v: from_arm(v, arm))
  return t


def write_arm_table(t, path, arm):
  """Write a pandas table whose columns are named as for B."""
  t = t.rename(columns=lambda c: to_arm(c, arm))
  if "status" in t:
    t = t.assign(status=t.status.map(lambda v: to_arm(v, arm)))
  t.to_csv(path, sep="\t", index=False)
