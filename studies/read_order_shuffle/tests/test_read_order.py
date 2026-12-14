"""Tests of the shuffling of reads and the comparison of the orders."""

import gzip
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import compare_orders  # noqa: E402
import read_lengths  # noqa: E402
import shuffle_reads  # noqa: E402


def fastq(n):
  return [f"@r{i}\n{'ACGT' * (i + 1)}\n+\n{'I' * 4 * (i + 1)}\n"
          for i in range(n)]


def test_shuffle_keeps_every_read_and_depends_on_the_seed():
  reads = fastq(50)
  a = shuffle_reads.shuffled(reads, 1)
  assert sorted(a) == sorted(reads)
  assert a == shuffle_reads.shuffled(reads, 1)
  assert a != shuffle_reads.shuffled(reads, 2)
  assert a != reads


def test_chunks_of_a_folder_are_read_in_the_order_they_were_written(tmp_path):
  for i in (10, 2, 1):
    with gzip.open(tmp_path / f"X_pass_barcode01_{i}.fastq.gz", "wt") as f:
      f.write(f"@read{i}\nACGT\n+\nIIII\n")
  names = [os.path.basename(p) for p in shuffle_reads.read_files(str(tmp_path))]
  assert names == [f"X_pass_barcode01_{i}.fastq.gz" for i in (1, 2, 10)]
  first = list(shuffle_reads.all_records(str(tmp_path)))
  assert [r.split("\n")[0] for r in first] == ["@read1", "@read2", "@read10"]


def test_records_rejects_other_text(tmp_path):
  bad = tmp_path / "bad.fastq"
  bad.write_text("not a fastq\nfile\nat\nall\n")
  with open(bad) as f:
    try:
      list(shuffle_reads.records(f))
      assert False
    except ValueError:
      pass


def test_read_lengths_of_all_and_first_reads(tmp_path):
  path = tmp_path / "r.fastq"
  path.write_text("".join(fastq(10)))
  row = read_lengths.one(("s", str(path), 3))
  assert row[0] == "s" and row[1] == 10
  assert row[6] == 3                      # first reads counted
  assert row[8] == 8                      # median of 4, 8, 12


def summary(tmp_path, arm, sample, reference, subtype="H5N1", scheme="mbt",
            deletion=0.2):
  folder = tmp_path / sample / arm
  folder.mkdir(parents=True)
  seg = {"segment": 4, "gene": "HA", "reference": reference, "length": 100,
         "mean_depth": 10, "deletion": deletion, "internal_5p": 0.0,
         "internal_3p": 0.0}
  refs = tmp_path / "refs.fasta"
  refs.write_text(">r1\n" + "ACGT" * 25 + "\n>r2\n" + "ACGT" * 24 +
                  "ACGA\n")
  data = {"references": {"file": str(refs)},
          "scheme": {"choice": {"influenza_a_scheme": scheme}},
          "all": {"sample": {"subtype": subtype, "segments": [seg]}}}
  (folder / "flucut_summary.json").write_text(json.dumps(data))


def test_the_comparison_counts_the_other_references(tmp_path):
  flucut = tmp_path / "flucut"
  flucut.mkdir()
  for arm, ref, sub in (("order", "r1", "H5N1"), ("seed1", "r1", "H5N1"),
                        ("seed2", "r2", "H5N2")):
    summary(flucut, arm, "s", ref, subtype=sub,
            deletion=0.2 if ref == "r1" else 0.3)
  samples = tmp_path / "samples.tsv"
  samples.write_text("s\treads.fastq\n")
  out = tmp_path / "results"
  sys.argv = ["compare_orders.py", str(samples), str(flucut), "2", str(out)]
  compare_orders.main()
  rows = (out / "reference_choice.tsv").read_text().splitlines()
  head, row = rows[0].split("\t"), dict(zip(rows[0].split("\t"),
                                            rows[1].split("\t")))
  assert "seeds_different" in head
  assert row["seeds"] == "2" and row["seeds_same"] == "1"
  assert row["seeds_different"] == "1" and row["other_references"] == "r2"
  assert float(row["max_difference"]) == 0.01
  summary_rows = {r.split("\t")[0]: r.split("\t")[1] for r in
                  (out / "summary.tsv").read_text().splitlines()[1:]}
  assert summary_rows["segments_with_a_different_reference"] == "1"
  assert summary_rows["samples_with_another_subtype"] == "1"
  assert summary_rows["samples_with_another_scheme"] == "0"
