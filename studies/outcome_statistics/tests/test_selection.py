"""Filters and terms of the definitions of the statistics."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import pytest  # noqa: E402
import selection as sel  # noqa: E402


def test_an_empty_filter_holds_for_every_row():
  assert sel.parse_filter("") == []
  assert sel.passes({"a": "x"}, sel.parse_filter(""))


def test_in_and_not_in_with_spaces_in_the_column_name():
  f = sel.parse_filter("aa without flucut in K,I/K; aa with flucut not in –")
  assert f == [("aa without flucut", False, {"K", "I/K"}),
               ("aa with flucut", True, {"–"})]
  row = {"aa without flucut": "I/K", "aa with flucut": "I"}
  assert sel.passes(row, f)
  assert not sel.passes(dict(row, **{"aa with flucut": "–"}), f)
  assert not sel.passes(dict(row, **{"aa without flucut": "I"}), f)


def test_a_filter_on_a_missing_column_is_an_error():
  with pytest.raises(KeyError):
    sel.passes({"a": "x"}, sel.parse_filter("b in x"))


def test_text_that_is_not_a_filter_is_refused():
  with pytest.raises(ValueError):
    sel.parse_filter("chemistry R10")


def test_terms_by_class_and_kind():
  terms = sel.parse_terms(["majority:substitution", "threshold"])
  assert sel.in_terms({"class": "majority", "kind": "substitution"}, terms)
  assert not sel.in_terms({"class": "majority", "kind": "indel"}, terms)
  assert sel.in_terms({"class": "threshold", "kind": "anything"}, terms)
  assert not sel.in_terms({"class": "breakpoint", "kind": ""}, terms)
  assert sel.in_terms({"class": "x", "kind": "y"}, sel.parse_terms(["all"]))
