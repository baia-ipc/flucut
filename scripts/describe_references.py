# (c) 2026 Giorgio Gonnella
"""Describe the built-in references of flucut: one row per record, with
its subtype, host, country, year, lineage where the record states it,
and the publication.

The accessions come from metadata/references.yaml (groups of a set).
Each record is read from its GenBank entry (NCBI nuccore, E-utilities;
the helper http_get of scripts/fetch_references.py). Where a field of
the entry is empty, host, place and year are taken from the strain
name (A/swine/Iowa/0308OCT-AU/2025: host swine, place Iowa, year
2025; a strain name without a host is a human isolate).

Output (tab-separated, one row per accession):

  virus, set_version, group, segment, subtype, accession, strain, host,
  host_class, country, year, lineage, publication

host_class is human, swine, avian, other mammal, environment or
unknown. lineage is
filled only where the entry names it (pdm09, Victoria, Yamagata);
GenBank holds no other lineage or clade, and flucut calls none.
publication is "First author et al., journal (year)" of the first
published reference of the entry, or "GenBank submission" when the
entry has only a direct submission.

Usage:

  python3 scripts/describe_references.py metadata/references.yaml \\
      references.tsv [--cache entries.gb] [--extra-publications file.tsv]

The GenBank entries are kept in --cache (fetched when it is missing),
so the table can be made again without the network. Most records are
direct submissions. --extra-publications is a table (accession,
publication) of the publications of such records found in PubMed, which
replace "GenBank submission".
"""

import argparse
import os
import re
import sys
import time
import urllib.parse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_references import http_get  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BATCH = 100
AVIAN = re.compile(
    r"chicken|duck|goose|geese|swan|turkey|quail|gull|teal|mallard|anas|"
    r"avian|bird|pigeon|heron|tern|shorebird|wild|falcon|pheasant|"
    r"guinea|ostrich|emu|crow|egret|stork|shearwater|sandpiper|stint|"
    r"pintail|wigeon|garganey|shoveler|gadwall|coot|cygnus|anser|aythya|"
    r"branta|larus|gallus|meleagris|turnstone|chroicocephalus|spatula|"
    r"aix |ibis|arenaria|charadriiformes|curlew|tadorna|rissa|leucophaeus|"
    r"clangula|pelican|dromaius|cairina|hawk|irere|ridibundus|tachyeres|"
    r"calidris|sterna|puffin|gannet|sula |fulmar", re.I)
OTHER_MAMMAL = re.compile(
    r"mink|seal|ferret|cat|dog|canine|equine|horse|bat|cattle|bovine|"
    r"tiger|camel|raccoon|racoon|fox|dolphin|whale|mammal|canis|feline|"
    r"felis|macaca|phoca|mus musculus|leptailurus|lontra|cow|bos |"
    r"vulpes|mustela|neovison|lynx|panthera|otter", re.I)


def read_groups(yaml_path):
  """[(virus, set_version, group, [accessions])] from references.yaml."""
  rows, virus, version, group = [], None, None, None
  for line in open(yaml_path):
    m = re.match(r"- set:\s*(\S+)", line)
    if m:
      virus = m.group(1)
    m = re.match(r"\s+version:\s*(\S+)", line)
    if m:
      version = m.group(1)
    m = re.match(r"- group:\s*(\S+)", line)
    if m:
      group = m.group(1)
    m = re.match(r"\s+accessions:\s*(.*)", line)
    if m:
      rows.append((virus, version, group, m.group(1).split()))
  return rows


def fetch_entries(accessions, cache):
  """The GenBank flat file of every accession, from the cache or NCBI."""
  if os.path.exists(cache):
    return open(cache).read()
  text = []
  for i in range(0, len(accessions), BATCH):
    query = urllib.parse.urlencode(
        {"db": "nuccore", "id": ",".join(accessions[i:i + BATCH]),
         "rettype": "gb", "retmode": "text"})
    text.append(http_get(EUTILS + "?" + query))
    time.sleep(1)
  joined = "".join(t if isinstance(t, str) else t.decode() for t in text)
  open(cache, "w").write(joined)
  return joined


def qualifiers(entry):
  """The qualifiers of the source feature of one entry, by name."""
  m = re.search(r"\n     source .*?(?=\n     \S|\nORIGIN)", entry, re.S)
  out = {}
  for name, value in re.findall(
      r'/(\w+)=("(?:[^"]|\n)*?"|\S+)', m.group(0) if m else ""):
    out.setdefault(name, re.sub(r'\s+', " ", value.strip('"')))
  return out


def first_publication(entry):
  """'First author et al., journal (year)' of the first reference that
  is not a direct submission; None when there is none."""
  for block in re.split(r"\n(?=REFERENCE )", entry)[1:]:
    journal = re.search(r"\n  JOURNAL\s+(.*?)(?=\n {0,3}\S)", block, re.S)
    if not journal or "Submitted" in journal.group(1):
      continue
    authors = re.search(r"\n  AUTHORS\s+(.*?)(?=\n {0,3}\S)", block, re.S)
    first = (authors.group(1).split(",")[0].split(" and ")[0]
             if authors else "")
    first = re.sub(r"\s+", " ", first).strip()
    j = re.sub(r"\s+", " ", journal.group(1)).strip()
    return f"{first} et al., {j}" if first else j
  return None


def strain_parts(strain):
  """(host, place, year) from a strain name such as A/swine/Iowa/1/2025."""
  parts = re.sub(r"\(H\d+N\d+\).*$", "", strain).split("/")
  host = parts[1] if len(parts) == 5 else "Homo sapiens"
  place = parts[-3] if len(parts) >= 4 else ""
  m = re.search(r"(\d{2,4})\D*$", parts[-1]) if parts else None
  year = ""
  if m:
    y = m.group(1)
    year = y if len(y) == 4 else (
        ("20" if int(y) <= 26 else "19") + y)
  return host, place, year


def host_class(host):
  h = host.lower()
  if not h or h == "unknown":
    return "unknown"
  if "homo" in h or "human" in h:
    return "human"
  if h == "env" or "environment" in h:
    return "environment"
  if "swine" in h or "sus " in h or "sus scrofa" in h or "pig" in h:
    return "swine"
  if AVIAN.search(h):
    return "avian"
  if OTHER_MAMMAL.search(h):
    return "other mammal"
  return "unknown"


def lineage_of(text):
  for word, name in (("pdm09", "pdm09"), ("Victoria", "Victoria"),
                     ("Yamagata", "Yamagata")):
    if word.lower() in text.lower():
      return name
  return ""


def describe(entry):
  """The row fields of one GenBank entry."""
  q = qualifiers(entry)
  strain = q.get("strain") or q.get("isolate", "")
  s_host, s_place, s_year = strain_parts(strain)
  host = q.get("host") or s_host
  place = q.get("geo_loc_name") or q.get("country") or s_place
  country = place.split(":")[0].strip()
  date = q.get("collection_date", "")
  year = (re.search(r"\d{4}", date).group(0)
          if re.search(r"\d{4}", date) else s_year)
  definition = re.search(r"DEFINITION\s+(.*?)\nACCESSION", entry, re.S)
  lineage = lineage_of(strain + " " + (definition.group(1)
                                       if definition else ""))
  return {"strain": strain, "host": host, "host_class": host_class(host),
          "country": country, "year": year, "lineage": lineage,
          "publication": first_publication(entry) or "GenBank submission"}


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("references_yaml")
  ap.add_argument("output")
  ap.add_argument("--cache", default="reference_entries.gb")
  ap.add_argument("--extra-publications")
  args = ap.parse_args()
  groups = read_groups(args.references_yaml)
  accessions = [a for g in groups for a in g[3]]
  text = fetch_entries(accessions, args.cache)
  entries = {}
  for entry in text.split("\n//\n"):
    m = re.search(r"\nVERSION\s+(\S+)", entry)
    if m:
      entries[m.group(1)] = entry
  extra = {}
  if args.extra_publications:
    with open(args.extra_publications) as f:
      next(f)
      extra = dict(line.rstrip("\n").split("\t") for line in f)
  header = ["virus", "set_version", "group", "segment", "subtype",
            "accession", "strain", "host", "host_class", "country", "year",
            "lineage", "publication"]
  with open(args.output, "w") as out:
    out.write("\t".join(header) + "\n")
    for virus, version, group, accs in groups:
      for acc in accs:
        entry = entries[acc]
        d = describe(entry)
        if d["publication"] == "GenBank submission" and acc in extra:
          d["publication"] = extra[acc]
        seg = re.search(r"segment (\d)", entry)
        subtype = re.search(r"\((H\d+N\d+)\)|serotype=\"(H\d+N\d+)\"",
                            entry)
        sub = (subtype.group(1) or subtype.group(2)) if subtype else ""
        row = [virus, version, group, seg.group(1) if seg else "", sub,
               acc, d["strain"], d["host"], d["host_class"], d["country"],
               d["year"], d["lineage"], d["publication"]]
        out.write("\t".join(row) + "\n")


if __name__ == "__main__":
  main()
