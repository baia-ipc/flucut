"""Tests of the table by site (make test in code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from site_names import kind_column, site, template_residue  # noqa: E402
from table_by_site import assign_groups, count_sites, table_rows  # noqa: E402


def row(sample, residue, aa_before, aa_after, kind="substitution",
        attribution="internal priming", gene="HA", segment="4",
        before="AAA", after="ATA"):
  return {"sample_id": sample, "segment": segment, "gene": gene,
          "residue": residue, "aa_before": aa_before, "aa_after": aa_after,
          "codon_before": before, "codon_after": after, "before": "A",
          "after": "T", "kind": kind, "attribution": attribution,
          "cause": "internal priming"}


class Names(unittest.TestCase):
  def test_the_template_residue_comes_first(self):
    self.assertEqual(site(row("s", "351", "K", "I")), "HA I351K")

  def test_a_synonymous_change_keeps_the_residue(self):
    self.assertEqual(site(row("s", "586", "K", "K", gene="PB1")), "PB1 K586K")

  def test_an_unreadable_trimmed_call_leaves_the_template_unknown(self):
    self.assertEqual(template_residue("K", "X"), "?")
    self.assertEqual(site(row("s", "460", "K", "X", gene="PB1")), "PB1 ?460K")

  def test_a_mixture_is_written_as_called(self):
    self.assertEqual(site(row("s", "488", "E/K", "K", gene="PA")),
                     "PA K488E/K")


class Counting(unittest.TestCase):
  def test_groups_take_the_samples_of_their_value(self):
    got = assign_groups([("a", "H5Nx"), ("b", "Seasonal"), ("c", "")],
                        [("H5", "H5Nx"), ("Seasonal", "Seasonal")])
    self.assertEqual(got, {"a": "H5", "b": "Seasonal"})

  def test_an_empty_value_takes_the_rest(self):
    got = assign_groups([("a", ""), ("b", "x")], [("all", "")])
    self.assertEqual(got, {"a": "all", "b": "all"})

  def test_only_the_arm_and_no_indel_is_counted(self):
    rows = [row("a", "351", "K", "I"),
            row("b", "351", "K", "I", attribution="both"),
            row("c", "351", "K", "I", attribution="deletion cutting"),
            row("d", "351", "K", "I", attribution="neither"),
            row("e", "351", "K", "I", kind="indel")]
    by_site, _ = count_sites(rows)
    (cell,) = by_site.values()
    self.assertEqual(cell.samples, {"a", "b"})
    self.assertEqual(cell.also_deletions, 1)

  def test_indels_the_arm_makes_are_a_row_of_their_own(self):
    rows = [row("a", "351", "K", "I"),
            row("e", "351", "K", "I", kind="indel")]
    out = {r[1]: r for r in table_rows("g", rows)}
    self.assertEqual(out["indels the arm also makes, not attributed"][4], 1)
    self.assertEqual(out["all sites"][3], 1)    # substitutions
    self.assertEqual(out["all sites"][4], 0)    # indels


class KindColumnTest(unittest.TestCase):
  def test_a_base_that_becomes_n_is_a_base_to_ambiguity(self):
    self.assertEqual(kind_column({"kind": "support_lost", "before": "A"}),
                     "base to ambiguity")

  def test_a_code_that_becomes_n_is_an_ambiguity_to_ambiguity(self):
    self.assertEqual(kind_column({"kind": "support_lost", "before": "R"}),
                     "ambiguity to ambiguity")


if __name__ == "__main__":
  unittest.main()
