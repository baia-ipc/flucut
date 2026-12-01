#!/usr/bin/env python3
"""Junctions of each sample, their microhomology and their distance to the
primers, with the nulls of both.

For each sample: the deleted intervals of its amplicons (from `extract`)
are grouped into junctions per reference (junction_measures.
cluster_junctions). Each junction gets
- its microhomology, on the record the classifier mapped to, given the
  bases of the sample's consensus (IRMA on the trimmed reads with the
  deletion reads left whole, irma_uncut_dir;
  junction_sequences.adapted_sequence);
- the distance of each breakpoint to the nearest internal priming site of
  the sample, to the nearest site merged over the samples (found in at
  least --recurrent-site-min-samples samples, and within 5 bases of a
  priming site of a sample), and to the terminal primers.

A priming site is a site of the mapping with at least --site-min-reads
reads where the template under the primer differs from it at most at
--site-max-mismatches bases. Sites with more mismatches are amplicons that
begin with a primer joined to a position the primer cannot have annealed
to, such as the 3' flank of a junction; counting them would make the
distance to a site circular (junction_tables.py counts those that lie at
a breakpoint).

Nulls, --null-draws per junction of at least --null-min-reads reads:
- microhomology: the left breakpoint of the junction paired with the right
  breakpoint of another junction of the same sample and reference, drawn at
  random (pairs deleting fewer than 100 bases, the classifier's minimum, are
  dropped);
- distance to the primers: the same deletion length placed at random along
  the record, uniformly, with both flanks at least 30 bases long (the
  shortest flank the classifier maps);
- distance to the internal priming sites: the breakpoints kept where they
  are, and the sites of another sample mapped to the same record, drawn at
  random (an artefact joining an internally primed product needs that
  product in its own library).
The generator of each sample is seeded with --seed and the sample name.

Writes, per sample, into --out:
  junctions/<sample>.tsv.gz        one row per junction
  read_junctions/<sample>.tsv.gz   read, junction (one row per deleted
                                   interval of a read)
and into --work:
  null_microhomology/<sample>.tsv.gz
  null_proximity/<sample>.tsv.gz
  null_other_sites/<sample>.tsv.gz
  adapted/<sample>.fasta           the records with the sample's bases
The records are those of the reference set each sample was mapped to
(column references of --samples).
"""
import argparse
import glob
import gzip
import json
import os
import zlib
from collections import Counter
from multiprocessing import Pool

import numpy as np
import pandas as pd

from junction_measures import (breakpoints, cluster_junctions,  # noqa: E402
                               inside_sequence, internal_intervals,
                               microhomology, nearest_distance,
                               terminal_distances)
from junction_sequences import adapted_sequence  # noqa: E402
from Bio import SeqIO  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqRecord import SeqRecord  # noqa: E402
from studylib.sequences import fasta_by_name  # noqa: E402
from studylib.tables import read_frame  # noqa: E402

MIN_DELETION = 100   # mapping check: shorter gaps are indels of a read
MIN_FLANK = 30       # mapping check: shortest flank it maps
# gzip without a time stamp, so that two runs give identical files
GZIP = {"method": "gzip", "mtime": 0}
IRMA_GENE = {"MP": "M"}

ARGS = None
SITES = None
OTHER_SITES = None
RECURRENT = None
REFERENCES = None


def sample_file(sample: str) -> str:
  return sample + ".tsv.gz"


def consensus_by_gene(irma_dir: str) -> dict[str, list[str]]:
  """Plain consensus sequences of an IRMA run, by gene."""
  out: dict[str, list[str]] = {}
  for path in sorted(glob.glob(os.path.join(irma_dir, "*.fasta"))):
    name = os.path.basename(path)[:-len(".fasta")]
    parts = name.split("_")
    if len(parts) < 2:
      continue
    gene = IRMA_GENE.get(parts[1], parts[1])
    out.setdefault(gene, []).extend(
        fasta_by_name(path).values())
  return out


def adapt(refs: list[dict], irma_dir: str) -> dict[str, tuple[str, float]]:
  """Each chosen record with the bases of the sample's consensus of the
  same gene (the best aligned, if IRMA wrote several)."""
  cons = consensus_by_gene(irma_dir)
  out = {}
  for r in refs:
    record = REFERENCES[r["name"]]
    best = (record, 0.0)
    for c in cons.get(r["gene"], []):
      seq, ident = adapted_sequence(record, c)
      if ident > best[1]:
        best = (seq, ident)
    # a consensus of another subtype is not the sample's sequence there
    out[r["name"]] = best if best[1] >= 0.8 else (record, best[1])
  return out


def proximity(L: int, R: int, ref: dict, sites: np.ndarray,
              recurrent: np.ndarray) -> dict:
  t5, t3 = terminal_distances(L, R, ref["length"],
                              ref["terminus_12_bases"],
                              ref["terminus_13_bases"])
  return {"left_site_distance": nearest_distance(L, sites),
          "right_site_distance": nearest_distance(R, sites),
          "left_recurrent_site_distance": nearest_distance(L, recurrent),
          "right_recurrent_site_distance": nearest_distance(R, recurrent),
          "left_terminus_distance": t5, "right_terminus_distance": t3}


def process(row: dict) -> str:
  sample = row["sample_id"]
  a = ARGS
  paths = {k: os.path.join(a.work, k, sample_file(sample)) for k in
           ("null_microhomology", "null_proximity", "null_other_sites")}
  paths.update({k: os.path.join(a.out, k, sample_file(sample)) for k in
                ("junctions", "read_junctions")})
  if all(os.path.exists(p) for p in paths.values()):
    return f"{sample}: done before"
  rng = np.random.default_rng([a.seed, zlib.crc32(sample.encode())])
  summary = json.load(open(os.path.join(row["classifier_dir"],
                                        "classifier_summary.json")))
  refs = {r["name"]: r for r in summary["references"]}
  adapted = adapt(list(refs.values()), row["irma_uncut_dir"])
  os.makedirs(os.path.join(a.work, "adapted", os.path.dirname(sample)),
              exist_ok=True)
  with open(os.path.join(a.work, "adapted", sample + ".fasta"), "w") as f:
    records = (SeqRecord(Seq(adapted[name][0]), id=name, description=(
        f"{name} identity={adapted[name][1]:.4f}"))
        for name in sorted(adapted))
    SeqIO.write(records, f, "fasta-2line")

  reads = read_frame(os.path.join(a.reads, sample_file(sample)),
                     dtype={"read": str, "unit": int, "reference": str,
                            "strand": str, "deletions": str})
  # one row per deleted interval; intervals without a left flank are dropped
  pairs = [internal_intervals(d) for d in reads["deletions"]]
  reads = reads.loc[reads.index.repeat([len(x) for x in pairs])].copy()
  se = np.array([iv for x in pairs for iv in x], dtype=int).reshape(-1, 2)
  reads["s"], reads["e"] = se[:, 0], se[:, 1]

  jrows, mh_null, prox_null, other_null, read_map = [], [], [], [], []
  next_id = 0
  for ref_name in sorted(reads["reference"].unique()):
    ref = refs[ref_name]
    seq = adapted[ref_name][0]
    sub = reads[reads["reference"] == ref_name]
    sub = sub[inside_sequence(sub["s"].values, sub["e"].values, len(seq))]
    if sub.empty:
      continue
    counts = Counter(zip(sub["s"].tolist(), sub["e"].tolist()))
    junctions, assigned = cluster_junctions(counts, a.cluster_tolerance)
    sites = SITES.get((sample, ref_name), np.array([], dtype=np.int64))
    recurrent = RECURRENT.get(ref_name, np.array([], dtype=np.int64))
    others = [arr for smp, arr in OTHER_SITES.get(ref_name, [])
              if smp != sample]
    ids = np.arange(next_id, next_id + len(junctions))
    for jid, (s, e, n_reads, n_int) in zip(ids, junctions):
      L, R = breakpoints(s, e)
      jrows.append({"junction": int(jid), "reference": ref_name,
                    "gene": ref["gene"], "start": s, "end": e,
                    "left_breakpoint": L, "right_breakpoint": R,
                    "deletion_length": e - s + 1, "reads": n_reads,
                    "intervals": n_int,
                    "microhomology": microhomology(seq, s, e),
                    **proximity(L, R, ref, sites, recurrent)})
    # nulls, for the junctions with enough reads
    big = [i for i, j in enumerate(junctions) if j[2] >= a.null_min_reads]
    length, t12, t13 = ref["length"], ref["terminus_12_bases"], \
        ref["terminus_13_bases"]
    for bi, i in enumerate(big):
      s, e = junctions[i][:2]
      jid = int(ids[i])
      if len(big) > 1:
        partners = rng.choice(len(big) - 1, size=a.null_draws)
        for p in partners:
          j = big[p if p < bi else p + 1]
          e2 = junctions[j][1]
          if e2 - s + 1 < MIN_DELETION or e2 >= length:
            continue
          mh_null.append((jid, microhomology(seq, s, e2)))
      L0, R0 = breakpoints(s, e)
      if others:
        for k in rng.choice(len(others), size=a.null_draws):
          other_null.append((jid, min(
              nearest_distance(L0, others[k]),
              nearest_distance(R0, others[k]))))
      dlen = e - s + 1
      lo = t12 + MIN_FLANK                 # last base of the 5' flank
      hi = length - t13 - MIN_FLANK - dlen  # keeps a 30-base 3' flank
      if hi < lo:
        continue
      for L in rng.integers(lo, hi + 1, size=a.null_draws):
        L = int(L)
        R = L + dlen + 1
        d = proximity(L, R, ref, sites, recurrent)
        prox_null.append((jid, d["left_site_distance"],
                          d["right_site_distance"],
                          d["left_recurrent_site_distance"],
                          d["right_recurrent_site_distance"],
                          d["left_terminus_distance"],
                          d["right_terminus_distance"]))
    jmap = {k: int(ids[v]) for k, v in assigned.items()}
    read_map.append(pd.DataFrame({
        "read": sub["read"].values,
        "junction": [jmap[k] for k in zip(sub["s"].tolist(),
                                           sub["e"].tolist())]}))
    next_id += len(junctions)

  for p in paths.values():
    os.makedirs(os.path.dirname(p), exist_ok=True)
  jdf = pd.DataFrame(jrows)
  pd.DataFrame(mh_null, columns=["junction", "microhomology"]).to_csv(
      paths["null_microhomology"] + ".tmp", sep="\t", index=False,
      compression=GZIP)
  pd.DataFrame(prox_null, columns=[
      "junction", "left_site_distance", "right_site_distance",
      "left_recurrent_site_distance", "right_recurrent_site_distance",
      "left_terminus_distance", "right_terminus_distance"]).to_csv(
      paths["null_proximity"] + ".tmp", sep="\t", index=False,
      compression=GZIP)
  pd.DataFrame(other_null, columns=["junction", "site_distance"]).to_csv(
      paths["null_other_sites"] + ".tmp", sep="\t", index=False,
      compression=GZIP)
  rm = pd.concat(read_map) if read_map else \
      pd.DataFrame(columns=["read", "junction"])
  rm.sort_values(["read", "junction"]).drop_duplicates().to_csv(
      paths["read_junctions"] + ".tmp", sep="\t", index=False,
      compression=GZIP)
  # written last: its presence marks the sample as done
  for k in ("null_microhomology", "null_proximity", "null_other_sites",
            "read_junctions"):
    os.replace(paths[k] + ".tmp", paths[k])
  jdf.to_csv(paths["junctions"] + ".tmp", sep="\t", index=False,
             compression=GZIP)
  os.replace(paths["junctions"] + ".tmp", paths["junctions"])
  return (f"{sample}: {len(rm)} deleted intervals, {len(jdf)} junctions, "
          f"{int((jdf['reads'] >= a.null_min_reads).sum())} with "
          f">= {a.null_min_reads} reads")


def priming_sites(path: str, min_reads: int, max_mismatches: int
                  ) -> pd.DataFrame:
  """Sites of the mapping with enough reads and a template close to the
  primer (an unknown mismatch count, -1, is left out)."""
  s = read_frame(path)
  mm = pd.to_numeric(s["primer_template_mismatches"], errors="coerce")
  return s[(s["reads_mapping"] >= min_reads) & (mm >= 0) &
           (mm <= max_mismatches)]


def load_sites(sites: pd.DataFrame) -> dict:
  return {k: np.sort(g["position"].to_numpy(dtype=np.int64))
          for k, g in sites.groupby(["sample_id", "reference"])}


def load_recurrent(path: str, min_samples: int, sites: pd.DataFrame
                   ) -> dict:
  """Merged sites found in enough samples and within 5 bases of a
  priming site of a sample."""
  s = read_frame(path)
  s = s[s["samples"] >= min_samples]
  own = {k: np.sort(g["position"].to_numpy(dtype=np.int64))
         for k, g in sites.groupby("reference")}
  out = {}
  for ref, g in s.groupby("reference"):
    pos = own.get(ref, np.array([], dtype=np.int64))
    keep = [p for p in g["site_position"].astype(int)
            if 0 <= nearest_distance(p, pos) <= 5]
    out[ref] = np.sort(np.array(keep, dtype=np.int64))
  return out


def init(args, sites, recurrent, references):
  global ARGS, SITES, OTHER_SITES, RECURRENT, REFERENCES
  ARGS, SITES, RECURRENT, REFERENCES = args, sites, recurrent, references
  OTHER_SITES = {}
  for (smp, ref), arr in sorted(sites.items()):
    if arr.size:
      OTHER_SITES.setdefault(ref, []).append((smp, arr))


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--samples", required=True)
  p.add_argument("--reads", required=True)
  p.add_argument("--sites", required=True)
  p.add_argument("--recurrent-sites", required=True)
  p.add_argument("--cluster-tolerance", type=int, default=5)
  p.add_argument("--site-min-reads", type=int, default=20)
  p.add_argument("--site-max-mismatches", type=int, default=5)
  p.add_argument("--recurrent-site-min-samples", type=int, default=10)
  p.add_argument("--null-draws", type=int, default=10)
  p.add_argument("--null-min-reads", type=int, default=2)
  p.add_argument("--seed", type=int, required=True)
  p.add_argument("--jobs", type=int, default=4)
  p.add_argument("--work", required=True)
  p.add_argument("--out", required=True)
  p.add_argument("--only", help="comma-separated samples (for testing)")
  args = p.parse_args()
  samples = read_frame(args.samples, dtype=str)
  if args.only:
    samples = samples[samples["sample_id"].isin(args.only.split(","))]
  kept = priming_sites(args.sites, args.site_min_reads,
                       args.site_max_mismatches)
  sites = load_sites(kept)
  recurrent = load_recurrent(args.recurrent_sites,
                             args.recurrent_site_min_samples, kept)
  print(f"{len(kept)} priming sites in {kept['sample_id'].nunique()} "
        f"samples; {sum(len(v) for v in recurrent.values())} merged sites")
  references = {}
  for path in sorted(set(samples["references"])):
    references.update(fasta_by_name(path))
  rows = samples.to_dict("records")
  with Pool(args.jobs, initializer=init,
            initargs=(args, sites, recurrent, references)) as pool:
    for msg in pool.imap(process, rows):
      print(msg, flush=True)


if __name__ == "__main__":
  main()
