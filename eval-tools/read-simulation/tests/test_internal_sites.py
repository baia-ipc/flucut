"""Tests of the internal priming sites, the right tails and the truth
tables of the simulator."""

import gzip
import random

import pytest
from Bio.Seq import reverse_complement

from conftest import UNI12, run
from read_simulation import amplicon as amp
from read_simulation import primers, sites
from read_simulation.fasta import read_fasta


def table(path):
  with gzip.open(path, "rt") as f:
    head = f.readline().rstrip("\n").split("\t")
    return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def simulate(genome, outdir, *options):
  run("simulate", genome, outdir, "--reads-per-segment", 300, "--seed", 5,
      "--internal-share", 0, "--flank-max", 0, "--error-rate", 0.005,
      *options)
  return table(outdir / "truth.tsv.gz"), table(outdir / "ends.tsv.gz")


def test_site_rule():
  """The last 6 bases at most 1 mismatch, the last 2 none, at most 5 in all."""
  core = "AGCAAAAGCAGG"
  seq = "C" * 200 + "TGCAAAAGCAGG" + "C" * 200 + "AGCAAAAGCATG" + "C" * 200
  found = sites.sites_of_segment("s", seq, core, "AGTAGAAACAAGG")
  starts = {s.start: s.mismatches for s in found if s.end == "5p"}
  assert starts[200] == 1          # first base differs
  assert 412 not in starts         # the last 2 bases (GG) differ
  assert all(m <= 5 for m in starts.values())


def test_3p_sites_are_found_on_the_plus_strand():
  rc = reverse_complement("AGTAGAAACAAGG")
  seq = "G" * 300 + rc[:12] + "A" + "G" * 300
  found = [s for s in sites.sites_of_segment(
      "s", seq, "AGCAAAAGCAGG", "AGTAGAAACAAGG") if s.end == "3p"]
  assert [(s.start, s.mismatches) for s in found
          if s.start == 300] == [(300, 1)]
  assert found[0].distance == len(seq) - found[0].start - 13


def test_sites_are_drawn_by_mismatches():
  few = sites.Site("5p", "s", 100, 0, 100, 12)
  many = sites.Site("5p", "s", 200, 3, 200, 12)
  rng = random.Random(1)
  draws = [sites.draw_site([few, many], rng).start for _ in range(2000)]
  assert 0.85 < draws.count(100) / 2000 < 0.92   # 1 / (1 + 1/8)
  assert sites.draw_site([few, many], rng, after=150) == many
  assert sites.draw_site([few], rng, after=150) is None


def test_primer_bases_replace_the_template(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim", "--internal-5p-share", 1,
                         "--internal-3p-share", 1)
  assert any(t["category"] == "internal_5p" for t in truth)
  sim = tmp_path / "sim"
  seqs = {n: s for n, s, _ in read_fasta(sim / "genome.fasta")}
  reads = {}
  with gzip.open(sim / "reads.fastq.gz", "rt") as f:
    for i, line in enumerate(f):
      if i % 4 == 0:
        name = line[1:].strip()
      elif i % 4 == 1:
        reads[name] = line.strip()
  checked = 0
  for t, left in zip(truth, ends[0::2]):
    if t["category"] != "internal_5p" or left["origin"] != "internal":
      continue
    read = reads[t["read"]]
    if t["strand"] == "-":
      read = reverse_complement(read)
    start = int(left["site"])
    template = seqs[t["segment"]]
    # an error rate of 0.5% leaves most reads without errors
    if read[:12 + 20] == (UNI12.replace("R", read[3]) +
                          template[start + 12:start + 32]):
      checked += 1
  assert checked > 50


def test_both_ends_internal_in_one_segment(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim", "--internal-5p-share", 1,
                         "--internal-3p-share", 1)
  both = [(l, r) for l, r in zip(ends[0::2], ends[1::2])
          if l["origin"] == r["origin"] == "internal"]
  assert both
  for left, right in both:
    assert int(right["site"]) >= int(left["site"]) + 12 + sites.MIN_BODY


def test_internal_rates_are_separate(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim", "--internal-5p-share", 1)
  assert {e["origin"] for e in ends if e["end"] == "3p"} <= \
      {"terminal", "no primer"}
  assert any(e["origin"] == "internal" for e in ends if e["end"] == "5p")
  truth, ends = simulate(genome, tmp_path / "sim3", "--internal-3p-share", 1)
  assert {e["origin"] for e in ends if e["end"] == "5p"} <= \
      {"terminal", "no primer"}
  assert any(e["origin"] == "internal" for e in ends if e["end"] == "3p")


def test_right_tails(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim",
                         "--right-tails", "none:1,CGGGTTATT:1")
  tails = [e["tail"] for e in ends if e["end"] == "3p"]
  assert set(tails) == {"none", "CGGGTTATT"}
  assert 0.4 < tails.count("none") / len(tails) < 0.6
  # the template of the read is followed by the primer then its tail
  # (which a cut at the end can shorten)
  labels = [t["labels"] for t, e in zip(truth, ends[1::2])
            if t["strand"] == "+" and e["origin"] == "terminal"
            and e["tail"] == "CGGGTTATT" and t["kind"] == "full"]
  assert all(l.rstrip("t").endswith("p" * 6) for l in labels)
  assert any(l.endswith("p" * 13 + "t" * 9) for l in labels)


def test_truth_tables_name_origins_and_categories(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim", "--internal-5p-share",
                         0.3, "--internal-3p-share", 0.3)
  assert len(ends) == 2 * len(truth)
  assert {t["category"] for t in truth} <= {
      "terminal_5p", "internal_5p", "internal_3p", "fragment",
      "unplaced_fragment"}
  assert {e["origin"] for e in ends} <= {"terminal", "internal", "no primer"}
  for t, left, right in zip(truth, ends[0::2], ends[1::2]):
    assert (left["read"], left["end"], right["end"]) == (t["read"], "5p",
                                                         "3p")
    if t["kind"] == "dimer":
      assert t["category"] == "unplaced_fragment"
    elif left["origin"] == "internal":
      assert t["category"] == "internal_5p"
    elif right["origin"] == "internal":
      assert t["category"] == "internal_3p"
    elif left["origin"] == "terminal":
      assert t["category"] == "terminal_5p"
    else:
      assert t["category"] == "fragment"
    for e in (left, right):
      if e["origin"] == "internal":
        assert int(e["distance"]) >= 15 and int(e["mismatches"]) <= 5
        assert int(e["kept"]) >= 6
      elif e["origin"] == "no primer":
        assert int(e["kept"]) < 6 or t["kind"] == "dimer"


def test_end_position_of_a_terminal_end(genome, tmp_path):
  truth, ends = simulate(genome, tmp_path / "sim")
  seg_len = {n: len(s) for n, s, _ in read_fasta(genome)}
  for t, left, right in zip(truth, ends[0::2], ends[1::2]):
    if left["origin"] == "terminal":
      assert left["position"] == "13" and left["site"] == "0"
    if right["origin"] == "terminal":
      assert int(right["position"]) == seg_len[t["segment"]] - 13


def test_amplicon_with_both_sites_keeps_primers():
  seq = "".join(random.Random(2).choice("ACGT") for _ in range(800))
  pair = primers.pair_of({1: primers.PRIMERS_A["uni"]}, 1)
  s5 = sites.Site("5p", "s", 100, 2, 100, 12)
  s3 = sites.Site("3p", "s", 600, 2, 187, 13)
  for seed in range(100):
    got = amp.amplicon(seq, pair, random.Random(seed), s5, s3,
                       broken_share=0)
    if [e.kept for e in got.ends] == [12, 13]:
      break
  assert got.category == "internal_5p" and got.kind == "internal"
  assert [e.origin for e in got.ends] == ["internal", "internal"]
  assert got.seq[12:-13] == seq[112:600]
  assert got.labels == "i" * 12 + "T" * 488 + "i" * 13


@pytest.mark.parametrize("tails", ["scheme:1", "none:1", "ACGT:1"])
def test_parse_right_tails(tails):
  assert primers.parse_right_tails(tails)[1] == [1.0]


def fake_flucut(simdir, path, wrong_read=None):
  """Reads with the tags flucut would write if it agreed with the truth
  (all but <wrong_read>, which gets terminal ends and the category
  terminal_5p)."""
  truth, ends = table(simdir / "truth.tsv.gz"), table(simdir / "ends.tsv.gz")
  with gzip.open(path, "wt") as f:
    for t, left, right in zip(truth, ends[0::2], ends[1::2]):
      if t["kind"] in ("dimer", "joined"):
        continue
      tags = []
      for end, e, side in (("l", left, "fl"), ("r", right, "fr")):
        if e["origin"] == "no primer" or t["read"] == wrong_read:
          origin = "terminal" if t["read"] == wrong_read else None
        else:
          origin = e["origin"]
        if origin:
          tags += ["%s:Z:x" % side, "o%s:Z:%s" % (end, origin)]
      category = "terminal_5p" if t["read"] == wrong_read else t["category"]
      f.write("@%s\t%s\tct:Z:%s\nACGT\n+\nIIII\n"
              % (t["read"], "\t".join(tags), category))


def test_score_end_calls(genome, tmp_path):
  sim = tmp_path / "sim"
  truth, ends = simulate(genome, sim, "--internal-5p-share", 0.3,
                         "--internal-3p-share", 0.3)
  wrong = next(t["read"] for t, left in zip(truth, ends[0::2])
               if left["origin"] == "internal")
  fake_flucut(sim, tmp_path / "flucut.fastq.gz")
  rows = [l.split("\t") for l in run(
      "score-end-calls", sim, tmp_path / "flucut.fastq.gz",
      tmp_path / "scores").strip().split("\n")]
  assert rows[0][:2] == ["what", "value"]
  for row in rows[1:]:
    assert row[5:] in (["1.0000", "1.0000"], [".", "."])
  fake_flucut(sim, tmp_path / "wrong.fastq.gz", wrong)
  out = run("score-end-calls", sim, tmp_path / "wrong.fastq.gz")
  row = next(l.split("\t") for l in out.split("\n")
             if l.startswith("5p_origin"))
  assert float(row[6]) < 1.0 and row[5] == "1.0000"
  assert (tmp_path / "scores" / "confusion.tsv").exists()
  per_read = (tmp_path / "scores" / "per_read.tsv").read_text()
  assert "5p_distance" in per_read.split("\n")[0]


def test_stored_spelling_of_the_5p_terminal_category(tmp_path):
  """A truth table or a read of flucut with the category `full` is read
  as `terminal_5p`."""
  from read_simulation import score_end_calls as score
  sim = tmp_path / "sim"
  with gzip.open(tmp_path / "t.fastq.gz", "wt") as f:
    f.write("@a\tfl:Z:x\tol:Z:terminal\tct:Z:full\nACGT\n+\nIIII\n")
  tags = score.read_tags(str(tmp_path / "t.fastq.gz"))
  assert score.calls(tags["a"])[2] == "terminal_5p"
  sim.mkdir()
  with gzip.open(sim / "truth.tsv.gz", "wt") as f:
    f.write("read\tsegment\tkind\tcategory\na\t4\tfull\tfull\n")
  with gzip.open(sim / "ends.tsv.gz", "wt") as f:
    f.write("read\tend\torigin\tsite\tdistance\tmismatches\ttail\tkept\n")
  assert score.load_truth(str(sim))["a"]["category"] == "terminal_5p"
