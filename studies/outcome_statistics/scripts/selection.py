"""Choosing rows of a table by filters written as text.

A filter is "<column> in <value>,<value>" or "<column> not in <value>,...";
several filters are joined by "; " and must all hold. An empty filter
holds for every row. A term of a family of tests is "<class>",
"<class>:<kind>,<kind>" or "all".
"""

import re

_FILTER = re.compile(r"^(?P<column>.+?) (?P<op>not in|in) (?P<values>.*)$")


def parse_filter(text):
  """[(column, negated, set of values)] of a filter text."""
  out = []
  for part in (text or "").split("; "):
    part = part.strip()
    if not part:
      continue
    m = _FILTER.match(part)
    if not m:
      raise ValueError(f"not a filter: {part!r}")
    values = {v.strip() for v in m["values"].split(",")}
    out.append((m["column"], m["op"] == "not in", values))
  return out


def passes(row, conditions):
  """Whether a row (a dict) passes the parsed filter."""
  for column, negated, values in conditions:
    if column not in row:
      raise KeyError(f"no column {column!r}")
    if (row[column] in values) == negated:
      return False
  return True


def parse_terms(terms):
  """[(class or None for all, set of kinds or None)] of a list of
  terms."""
  out = []
  for term in terms:
    if term == "all":
      out.append((None, None))
      continue
    cls, _, kinds = term.partition(":")
    out.append((cls, {k for k in kinds.split(",") if k} or None))
  return out


def in_terms(row, terms):
  """Whether a row with columns class and kind is in one of the terms."""
  for cls, kinds in terms:
    if cls is None:
      return True
    if row["class"] == cls and (kinds is None or row["kind"] in kinds):
      return True
  return False
