#!/usr/bin/env python3
"""The site in the reads of one sample, class by class.

Usage: site_in_reads.py <sample>

The reads flucut wrote for each of its classes are mapped to the plain
consensus of the first arm (minimap2, map-ont, read as it is produced
and not kept). For every read whose alignment covers the site, the bases
between the first base of the anchor and the codons before it are taken
from the alignment, which gives the read's own motif, independent of
what the assembler called.

Writes, under results/by_sample/<sample>/:
  read_motifs.tsv    class, motif, reads: every motif seen, by class
  read_summary.tsv   one row per class: reads over the site, the
                     majority motif and its support, and the share of
                     reads whose motif has an insertion or a deletion,
                     at the site and in a control window of the same
                     width further upstream
  site_depth.tsv     depth by class, base by base, around the site
  read_ends.tsv      where the reads of each class begin and end, binned
  read_junctions.tsv the gaps inside the reads, by class, binned
"""

import collections
import glob
import os
import subprocess
import sys

import pysam
import run_files
from irma_before_after.irma_output import IrmaRun
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from studylib.sequences import translate_acgt as translate
from studylib.tables import write_tsv

SUMMARY_COLUMNS = ["sample_id", "reference", "length", "anchor_start",
                   "class", "reads_on_segment", "spanning", "site_majority",
                   "site_support", "site_nt_majority", "motif_majority",
                   "motif_support", "site_indel_rate", "control_indel_rate",
                   "site_modal_length", "control_modal_length",
                   "site_window_nt"]
MOTIF_COLUMNS = ["sample_id", "class", "nt_motif", "aa_motif", "reads"]
DEPTH_COLUMNS = ["sample_id", "class", "offset", "position", "depth"]
END_COLUMNS = ["sample_id", "class", "side", "position", "offset", "reads"]
GAP_COLUMNS = ["sample_id", "class", "from", "to", "from_offset",
               "to_offset", "reads"]


class Counts:
  """What is counted for one class of reads."""

  def __init__(self, window):
    self.site = collections.Counter()
    self.context = collections.Counter()
    self.depth = [0] * window
    self.starts = collections.Counter()
    self.ends = collections.Counter()
    self.junctions = collections.Counter()
    self.site_lengths = collections.Counter()
    self.control_lengths = collections.Counter()
    self.reads = 0


def window_bases(read, first, last):
  """The read's own bases between reference positions first and last
  (0-based, last excluded), or None where the alignment does not cover
  the whole window. A base the read inserts is kept with the reference
  position it follows, so an insertion just before the anchor belongs to
  the site; a base the read deletes is missing. The length of the result
  is therefore last - first unless the read has an insertion or a
  deletion in the window."""
  if read.reference_start > first or read.reference_end < last:
    return None
  seq = read.query_sequence
  if not seq:
    return None
  r, q, out = read.reference_start, 0, []
  for op, n in read.cigartuples:
    if op in (0, 7, 8):                   # aligned
      a, b = max(r, first), min(r + n, last)
      if a < b:
        out.append(seq[q + a - r:q + b - r])
      r += n
      q += n
    elif op == 1:                         # insertion, after base r-1
      if first <= r - 1 < last:
        out.append(seq[q:q + n])
      q += n
    elif op in (2, 3):                    # deletion
      r += n
    elif op == 4:                         # soft clip
      q += n
    if r > last:                          # an insertion at the right
      break                               # edge still belongs inside
  return "".join(out)


def scan(alignments, name, start, site, conf, counts):
  """Count one class of reads. `start` is the 1-based first base of the
  anchor on the consensus."""
  reads = conf["reads"]
  control = int(reads["control_offset"])
  window = int(reads["depth_window"])
  binsize = int(reads["bin"])
  min_gap = int(reads["min_gap"])
  site_first, site_last = start - 1 - site.site_nt, start - 1
  ctrl_first, ctrl_last = site_first - control, site_last - control
  ctx_first = start - 1 - site.up_nt
  low = start - 1 - window
  for read in alignments:
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
      continue
    if read.reference_name != name:
      continue
    counts.reads += 1
    counts.starts[read.reference_start // binsize * binsize] += 1
    counts.ends[(read.reference_end - 1) // binsize * binsize] += 1
    for a, b in read.get_blocks():
      for p in range(max(a, low), min(b, low + 2 * window + 1)):
        counts.depth[p - low] += 1
    pos = read.reference_start
    for op, n in read.cigartuples or []:
      if op in (2, 3):
        if n >= min_gap:
          counts.junctions[(pos // binsize * binsize,
                            (pos + n) // binsize * binsize)] += 1
        pos += n
      elif op in (0, 7, 8):
        pos += n
    ctrl = window_bases(read, ctrl_first, ctrl_last)
    if ctrl is not None:
      counts.control_lengths[len(ctrl)] += 1
    bases = window_bases(read, site_first, site_last)
    if bases is None:
      continue
    counts.site_lengths[len(bases)] += 1
    down = window_bases(read, site_last, site_last + site.down_nt)
    if down is None or len(down) < site.down_nt:
      continue
    down = down[:site.down_nt]
    # the site proper, read in the frame of the anchor: whole codons
    # counted back from its first base
    whole = bases[-(len(bases) // 3 * 3):] if len(bases) >= 3 else ""
    counts.site[(whole, translate(whole))] += 1
    ctx = window_bases(read, ctx_first, site_last)
    if ctx is not None:
      keep = ctx[-(len(ctx) // 3 * 3):] if len(ctx) >= 3 else ""
      counts.context[(keep + down,
                      translate(keep) + "|" + translate(down))] += 1


def mapped_reads(reference, reads, threads):
  """The reads mapped to the consensus, as minimap2 produces them."""
  p = subprocess.Popen(
      [os.environ.get("MINIMAP2", "minimap2"), "-t", str(threads), "-ax",
       "map-ont", "--secondary=no", reference, reads],
      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
  with pysam.AlignmentFile(p.stdout, "r") as sam:
    yield from sam
  p.stdout.close()
  p.wait()


def class_reads(directory, cls):
  """The reads flucut wrote for one of its classes. flucut writes a file
  for every class, so a missing one is an error."""
  for name in run_files.flucut_names(cls):
    found = sorted(glob.glob(os.path.join(directory, f"*.{name}.fastq.gz")))
    if found:
      return found[0]
  raise FileNotFoundError(f"{directory}: no *.{cls}.fastq.gz for class "
                          f"{cls}")


def modal_share(counter):
  """The most frequent value, its share, and the total."""
  total = sum(counter.values())
  if not total:
    return None, None, 0
  value, n = counter.most_common(1)[0]
  return value, n / total, total


def summary_rows(sid, name, sequence, start, site, conf, counts):
  rows, motifs = [], []
  for cls in run_files.classes(conf):
    c = counts[cls]
    site_aa, site_nt = collections.Counter(), collections.Counter()
    for (n, a), k in c.site.items():
      site_nt[n] += k
      site_aa[a] += k
    ctx_aa = collections.Counter()
    for (_, a), k in c.context.items():
      ctx_aa[a] += k
    s_aa, s_share, spanning = modal_share(site_aa)
    s_nt, _, _ = modal_share(site_nt)
    m_aa, m_share, _ = modal_share(ctx_aa)
    site_len, site_ok, site_n = modal_share(c.site_lengths)
    ctrl_len, ctrl_ok, ctrl_n = modal_share(c.control_lengths)
    rows.append({
        "sample_id": sid, "reference": name, "length": len(sequence),
        "anchor_start": start, "class": cls, "reads_on_segment": c.reads,
        "spanning": spanning, "site_majority": s_aa or "",
        "site_nt_majority": s_nt or "",
        "site_support": f"{s_share:.4f}" if s_share is not None else "",
        "motif_majority": m_aa or "",
        "motif_support": f"{m_share:.4f}" if m_share is not None else "",
        "site_indel_rate": f"{1 - site_ok:.4f}" if site_n else "",
        "control_indel_rate": f"{1 - ctrl_ok:.4f}" if ctrl_n else "",
        "site_modal_length": site_len if site_n else "",
        "control_modal_length": ctrl_len if ctrl_n else "",
        "site_window_nt": site.site_nt})
    for (n, a), k in sorted(c.site.items(), key=lambda x: (-x[1], x[0])):
      motifs.append({"sample_id": sid, "class": cls, "nt_motif": n,
                     "aa_motif": a, "reads": k})
  return rows, motifs


def position_rows(sid, start, conf, counts):
  depth, ends, gaps = [], [], []
  window = int(conf["reads"]["depth_window"])
  for cls in run_files.classes(conf):
    c = counts[cls]
    for i, d in enumerate(c.depth):
      if d:
        depth.append({"sample_id": sid, "class": cls, "offset": i - window,
                      "position": start - window + i, "depth": d})
    for side, counter in (("start", c.starts), ("end", c.ends)):
      for p, k in sorted(counter.items()):
        ends.append({"sample_id": sid, "class": cls, "side": side,
                     "position": p, "offset": p - start + 1, "reads": k})
    for (a, b), k in sorted(c.junctions.items()):
      gaps.append({"sample_id": sid, "class": cls, "from": a, "to": b,
                   "from_offset": a - start + 1, "to_offset": b - start + 1,
                   "reads": k})
  return depth, ends, gaps


def write_empty(sid):
  for name, columns in (("read_summary.tsv", SUMMARY_COLUMNS),
                        ("read_motifs.tsv", MOTIF_COLUMNS),
                        ("site_depth.tsv", DEPTH_COLUMNS),
                        ("read_ends.tsv", END_COLUMNS),
                        ("read_junctions.tsv", GAP_COLUMNS)):
    write_tsv(run_files.by_sample(sid, name), [], columns)


def main():
  sid = sys.argv[1]
  ds = run_files.dataset()
  conf = run_files.settings()
  site = run_files.site(conf)
  sample = run_files.sample_of(ds, sid)
  threads = int(os.environ.get("THREADS", "8"))
  first_arm = run_files.arms(conf)[0][1]
  irma = IrmaRun(sample[first_arm])
  name = irma.segment_name(site.segment)
  sequence = irma.plain(site.segment)
  start = site.anchor_start(sequence) if sequence else None
  if start is None:
    write_empty(sid)
    print(f"{sid}: no {site.gene} consensus with the anchor in arm "
          f"{run_files.arms(conf)[0][0]}")
    return
  # the whole consensus of the arm: the reads of a class are mapped to
  # every segment, as they were written
  work = os.path.join(run_files.out(), "work", "consensus")
  os.makedirs(work, exist_ok=True)
  reference = os.path.join(work, sid.replace("/", "_") + ".fasta")
  with open(reference, "w") as f:
    SeqIO.write(read_fasta_of(irma), f, "fasta-2line")
  counts = {}
  for cls in run_files.classes(conf):
    c = Counts(2 * int(conf["reads"]["depth_window"]) + 1)
    reads = class_reads(sample["flucut_classes_dir"], cls)
    scan(mapped_reads(reference, reads, threads), name, start, site, conf, c)
    counts[cls] = c
  rows, motifs = summary_rows(sid, name, sequence, start, site, conf, counts)
  depth, ends, gaps = position_rows(sid, start, conf, counts)
  write_tsv(run_files.by_sample(sid, "read_summary.tsv"), rows,
            SUMMARY_COLUMNS)
  write_tsv(run_files.by_sample(sid, "read_motifs.tsv"), motifs,
            MOTIF_COLUMNS)
  write_tsv(run_files.by_sample(sid, "site_depth.tsv"), depth, DEPTH_COLUMNS)
  write_tsv(run_files.by_sample(sid, "read_ends.tsv"), ends, END_COLUMNS)
  write_tsv(run_files.by_sample(sid, "read_junctions.tsv"), gaps,
            GAP_COLUMNS)
  print(f"{sid}: " + " ".join(f"{c}={counts[c].reads}"
                              for c in run_files.classes(conf)))


def read_fasta_of(irma):
  """Every segment of an IRMA run, as records named by their first word."""
  out = []
  for path in sorted(glob.glob(f"{irma.path}/*.fasta")):
    out += [SeqRecord(Seq(str(r.seq).upper()), id=r.id, description="")
            for r in SeqIO.parse(path, "fasta")]
  return out


if __name__ == "__main__":
  main()
