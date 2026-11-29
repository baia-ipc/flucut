"""Find recent complete genomes of a subtype in GenBank.

Searches GenBank (nuccore) for the HA records of a subtype published in
the years given, keeps those which begin and end with the conserved
termini (Uni12 within one mismatch at the start, the Uni13 terminus at
the end), and for each of their isolates looks for the other seven
segments with both termini as well. An isolate is a candidate if all
eight are found and none is in the built-in reference set.

The requests carry no name or email, only a generic client name.

Usage: read-simulation find-genomes <subtype> <first year> <last year>
    <builtin references.fasta> [<max HA records>]
Output: a TSV table on the standard output: strain, the accessions of
segments 1 to 8 (comma-separated), publication years; one line per
candidate isolate, sorted by strain.
"""

import re
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
STARTS = ("AGCAAAAGCAGG", "AGCGAAAGCAGG")
END = "CCTTGTTTCTACT"
TOOL = {"tool": "sequence-benchmark"}


def get(endpoint, params):
  data = urllib.parse.urlencode(dict(params, **TOOL)).encode()
  for attempt in range(5):
    try:
      with urllib.request.urlopen(EUTILS + endpoint, data, timeout=120) as r:
        time.sleep(0.4)
        return r.read().decode()
    except OSError:
      time.sleep(2 + 3 * attempt)
  raise SystemExit("NCBI did not answer: %s" % endpoint)


def search(term, retmax):
  text = get("esearch.fcgi", {"db": "nuccore", "term": term,
                              "retmax": retmax})
  return re.findall(r"<Id>(\d+)</Id>", text)


def fasta(ids):
  """(accession, description, sequence) of the records."""
  out = []
  for i in range(0, len(ids), 200):
    text = get("efetch.fcgi", {"db": "nuccore", "id": ",".join(ids[i:i + 200]),
                               "rettype": "fasta", "retmode": "text"})
    for block in text.split(">")[1:]:
      head, _, seq = block.partition("\n")
      acc, _, desc = head.partition(" ")
      out.append((acc, desc, seq.replace("\n", "").upper()))
  return out


def mismatches(a, b):
  return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def complete(seq):
  return min(mismatches(seq[:12], s) for s in STARTS) <= 1 and \
      mismatches(seq[-13:], END) <= 1


def strain(desc):
  m = re.search(r"\((A/[^()]*(?:\([^()]*\))?[^()]*)\(H\d+N\d+\)\)", desc)
  return m.group(1) if m else None


def segment(desc):
  m = re.search(r"segment (\d)", desc)
  return int(m.group(1)) if m else None


def main(argv=None):
  argv = argv if argv is None else argv
  if len(argv) not in (4, 5):
    sys.exit(__doc__)
  subtype, first, last, builtin = argv[:4]
  max_ha = int(argv[4]) if len(argv) == 5 else 2000
  known = set()
  with open(builtin) as f:
    for line in f:
      if line.startswith(">"):
        known.add(line[1:].split()[0])
  term = ('"Influenza A virus"[Organism] AND %s[All Fields] AND '
          '"segment 4"[All Fields] AND 1700:1800[SLEN] AND %s:%s[PDAT]'
          % (subtype, first, last))
  has = [r for r in fasta(search(term, max_ha)) if complete(r[2])]
  strains = sorted({strain(d) for _, d, _ in has} - {None})
  print("strain\taccessions\tyears", flush=True)
  for name in strains:
    term = '"%s"[All Fields] AND "Influenza A virus"[Organism]' % name
    found = {}
    for acc, desc, seq in fasta(search(term, 60)):
      n = segment(desc)
      if n and strain(desc) == name and complete(seq) and n not in found:
        found[n] = acc
    if sorted(found) == list(range(1, 9)) and \
        not known & set(found.values()):
      print("%s\t%s\t%s-%s" % (name, ",".join(found[n] for n in range(1, 9)),
                               first, last), flush=True)


if __name__ == "__main__":
  main()
