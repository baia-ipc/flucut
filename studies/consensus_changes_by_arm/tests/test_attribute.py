"""Tests of the attribution of the changes (make test in code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from attribute_changes import arm_dir, attribute, key  # noqa: E402


def change(pos, before, after, segment="4", kind="substitution", near=""):
  return {"sample_id": "s", "segment": segment, "pos_before": pos,
          "near_before": near, "before": before, "after": after,
          "kind": kind, "class": "base_changed"}


class Attribution(unittest.TestCase):
  def test_arm_directory(self):
    self.assertEqual(
        arm_dir("analyses/consensus-tables/IRMA-flucut-default/set/r1", "x"),
        "analyses/consensus-tables/IRMA-flucut-x/set/r1")

  def test_a_run_of_irma_alone_has_no_flucut_in_its_directory(self):
    self.assertEqual(
        arm_dir("analyses/consensus-tables/IRMA-flucut-default/set/r1",
                "raw-rerun", ""),
        "analyses/consensus-tables/IRMA-raw-rerun/set/r1")

  def test_each_attribution(self):
    default = [change("10", "A", "G"), change("20", "C", "T"),
               change("30", "G", "A"), change("40", "T", "C")]
    priming = [change("10", "A", "G"), change("30", "G", "A")]
    deletions = [change("20", "C", "T"), change("30", "G", "A")]
    rows, only = attribute(default, priming, deletions)
    self.assertEqual([r["attribution"] for r in rows],
                     ["internal priming", "deletion cutting", "both",
                      "neither"])
    self.assertEqual(only, [])

  def test_the_call_decides(self):
    # the same position changed to another base is another change
    rows, only = attribute([change("10", "A", "G")],
                           [change("10", "A", "C")], [])
    self.assertEqual(rows[0]["attribution"], "neither")
    self.assertEqual(rows[0]["priming_arm_here"], "A>C")
    self.assertEqual(rows[0]["deletion_arm_here"], "")
    self.assertEqual([o["arm"] for o in only], ["internal priming"])

  def test_an_insertion_is_placed_by_its_neighbour(self):
    ins = change("", "-", "A", kind="insertion", near="55")
    self.assertEqual(key(ins)[2], "after55")


if __name__ == "__main__":
  unittest.main()
