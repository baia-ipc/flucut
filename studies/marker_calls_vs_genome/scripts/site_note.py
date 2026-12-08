"""What a consensus genome has at the site of a marker.

Reads the genome as genome_truth.py does and reports, in a few words:
the placement of the anchor (or why there is none), the ambiguity codes
among the bases of the anchor and the window, and a stop codon in the
reading frame of the anchor within UPSTREAM bases before the anchor (a
sign of a frameshift between the start of the protein and the site).
"""

import os

from genome_truth import (STOP, anchor_hits, load_definitions, marker_value,
                          pattern_tokens, place, read_fasta,
                          segment_sequences, translate, window_start)

UPSTREAM = 150
CLOSE = 3                # residues which may differ in the closest match
MARKERS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "..", "..", "..", "metadata", "markers.yaml")
_cache = {}


def definitions(markers_file):
  if markers_file not in _cache:
    _cache[markers_file] = load_definitions(markers_file)
  return _cache[markers_file]


def site_span(marker, seq, pos):
  """(first, last+1) base of the anchor and the window."""
  tokens = pattern_tokens(marker["anchor"])
  first = pos
  last = pos + 3 * len(tokens)
  if marker["kind"] != "span":
    begin = window_start(marker, pos, marker["anchor"])
    first, last = min(first, begin), max(last, begin + marker["window"])
  return first, min(last, len(seq))


def ambiguity(seq, first, last):
  bases = [b for b in seq[first:last] if b not in "ACGT"]
  return "".join(sorted(set(bases)))


def stop_upstream(seq, pos):
  """True if the frame of pos has a stop codon within UPSTREAM bases
  before pos."""
  begin = max(pos - UPSTREAM, pos % 3)
  return STOP in translate(seq[begin:pos])


def describe_absent(seq, marker, note):
  """Why the anchor is not placed: the closest match, with the residues
  which differ, and the ambiguity codes of its bases."""
  hits = anchor_hits(seq, marker["anchor"], 0, CLOSE)
  if not hits:
    return note + "; no match within %d residues" % CLOSE
  pos, different = hits[0]
  last = pos + 3 * len(pattern_tokens(marker["anchor"]))
  text = "%s; closest match differs in %d residues" % (note, different)
  codes = ambiguity(seq, pos, last)
  if codes:
    text += ", ambiguity code %s in it" % codes
  return text


def describe(seq, marker):
  pos, different, note = place(seq, marker["anchor"])
  if pos is None:
    return describe_absent(seq, marker, note)
  parts = []
  first, last = site_span(marker, seq, pos)
  codes = ambiguity(seq, first, last)
  if codes:
    parts.append("ambiguity code " + codes + " at the site")
  if stop_upstream(seq, pos):
    parts.append("stop codon in frame within %d bases before the site"
                 % UPSTREAM)
  if marker_value(seq, marker)[0] is None:
    parts.append(marker_value(seq, marker)[2])
  return "; ".join(parts) or "no ambiguity code, no stop codon in frame"


def site_note(genome_path, marker_name, markers_file=MARKERS_FILE):
  """The note of one marker (or cleavage-site) in a genome FASTA."""
  markers, site = definitions(markers_file)
  segments = segment_sequences(read_fasta(genome_path))
  if marker_name == "cleavage-site":
    marker = {"anchor": site["fusion_peptide"], "kind": "residues",
              "offset": -site["site_nt"], "window": site["site_nt"],
              "segment": 4}
  else:
    marker = [m for m in markers if m["marker"] == marker_name][0]
  seq = segments.get(marker["segment"])
  if seq is None:
    return "no such segment"
  return describe(seq, marker)
