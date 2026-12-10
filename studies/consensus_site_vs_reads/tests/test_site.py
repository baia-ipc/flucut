"""The site found by its anchor, and how its motif reads."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import pytest  # noqa: E402
import site_motif as sm  # noqa: E402

CONF = {"label": "cleavage site", "gene": "HA", "segment": 4,
        "anchor": "GLFGA", "anchor_residues": 8, "motif_residues": 11,
        "codons": 8, "min_orf_codons": 4, "basic_residues": "RK",
        "multibasic_min": 4, "multibasic_window": 6}

# a short gene: a start codon, 11 residues before the site, the
# multibasic site itself and the fusion peptide, then a tail
BEFORE = "ATGAATTCTCCTCAA"                      # M N S P Q
SITE = "AGAGAAAGAAGAAGAAAAAGA"                  # R E R R R K R
ANCHOR = "GGACTGTTTGGGGCTATAGCAGGC"             # G L F G A I A G
TAIL = "AATGTACCTTCAATACAAACAAGA"


@pytest.fixture
def site():
  return sm.Site(CONF)


def gene(site_bases=SITE, before=BEFORE):
  return before + site_bases + ANCHOR + TAIL


def test_anchor_is_found_in_any_frame(site):
  assert site.anchor_start(gene()) == len(BEFORE) + len(SITE) + 1
  assert site.anchor_start("AA" + gene()) == len(BEFORE) + len(SITE) + 3
  assert site.anchor_start("ACGT" * 10) is None


def test_motif_reads_the_residues_before_the_anchor(site):
  start = site.anchor_start(gene())
  nt, aa = site.motif_at(gene(), start)
  assert aa == "NSPQRERRRKR|GLFGAIAG"
  assert len(nt) == 3 * (11 + 8)


def test_a_motif_that_does_not_reach_back_far_enough_is_none(site):
  short = SITE + ANCHOR
  assert site.motif_at(short, site.anchor_start(short)) == (None, None)


def test_the_frame_is_intact_when_the_anchor_is_in_phase(site):
  start = site.anchor_start(gene())
  assert site.frame_shift(gene(), start) == 0
  nt, aa = site.motif_at(gene(), start)
  assert site.reading(aa, nt, 0) == "multibasic"


def test_a_base_too_many_breaks_the_frame(site):
  broken = gene(SITE + "A")
  start = site.anchor_start(broken)
  shift = site.frame_shift(broken, start)
  assert shift == 1
  nt, aa = site.motif_at(broken, start)
  assert site.reading(aa, nt, shift) == "frameshifted"


def test_a_codon_too_many_keeps_the_frame_and_adds_a_residue(site):
  longer = gene(SITE + "AGA")
  start = site.anchor_start(longer)
  nt, aa = site.motif_at(longer, start)
  assert site.frame_shift(longer, start) == 0
  assert site.basic_run(aa) == site.basic_run(
      site.motif_at(gene(), site.anchor_start(gene()))[1]) + 1


def test_a_monobasic_site_is_not_multibasic(site):
  mono = gene("AATGTACCTTCAATACAAACAAGA")      # N V P S I Q T R
  start = site.anchor_start(mono)
  nt, aa = site.motif_at(mono, start)
  assert site.reading(aa, nt, 0) == "monobasic"
  assert not site.is_multibasic(aa.split("|")[0])


def test_an_ambiguity_code_in_the_motif_is_seen(site):
  mixed = gene(SITE[:-1] + "R")
  start = site.anchor_start(mixed)
  nt, aa = site.motif_at(mixed, start)
  assert site.reading(aa, nt, 0) == "ambiguous"


def test_the_residues_of_the_site_are_the_last_codons(site):
  start = site.anchor_start(gene())
  _, aa = site.motif_at(gene(), start)
  assert site.site_residues(aa) == aa.split("|")[0][-8:]


def test_junction_rows_is_called_with_its_own_arguments():
  import ast
  import inspect
  import sample_consensus as sc
  n = len(inspect.signature(sc.junction_rows).parameters)
  src = open(sc.__file__).read()
  calls = [c for c in ast.walk(ast.parse(src))
           if isinstance(c, ast.Call)
           and getattr(c.func, "id", "") == "junction_rows"]
  assert calls and all(len(c.args) == n for c in calls)


def test_junctions_come_from_the_classifier_directory(tmp_path):
  import sample_consensus as sc
  conf = {"junctions": {"min_reads": 2}}
  empty = {"classifier_dir": str(tmp_path)}
  assert sc.junction_rows("s", empty, None, None, 10, conf) == []


def test_files_of_a_class_are_found_under_either_spelling(tmp_path):
  import run_files
  import site_in_reads
  assert run_files.flucut_names("full") == ["terminal_5p", "full"]
  assert run_files.flucut_names("terminal_5p") == ["terminal_5p", "full"]
  assert run_files.flucut_names("deletion") == ["deletion"]
  for spelling in ("full", "terminal_5p"):
    folder = tmp_path / spelling
    folder.mkdir()
    (folder / f"g.{spelling}.fastq.gz").write_text("")
    for cls in ("full", "terminal_5p"):
      assert site_in_reads.class_reads(str(folder), cls).endswith(
        f"g.{spelling}.fastq.gz")
