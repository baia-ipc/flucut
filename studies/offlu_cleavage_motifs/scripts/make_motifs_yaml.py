#!/usr/bin/env python3
"""Write metadata/cleavage_motifs.yaml from the OFFLU document
"Influenza A Cleavage Sites" (version 4 January 2022).

Usage:
    make_motifs_yaml.py <offlu.pdf> <out.yaml>

The motifs are read from the text of the PDF (every residue string that
ends in "/GLF"); the rows below say which virus, subtype and phenotype
each belongs to. The script stops if the motifs of a table of the PDF
are not exactly the motifs listed here, so that a mistake of
transcription cannot pass. The phenotype is LP, HP, or LP/HP where the
document lists both.
"""
import collections
import re
import sys

import pypdf

# (table, subtype, phenotype, label, motifs)
ROWS = [
    # Table 1: H5Nx HPAI viruses, by clade or by virus
    (1, "H5", "LP", "H5 low pathogenic consensus", ["PQRETR"]),
    (1, "H5", "HP", "H5N1 Gs/Gd lineage", ["PQRERRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 1",
     ["PQREERRKKR", "PQREGRRKKR", "PQRVGRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 2.1",
     ["PQRESRRKK", "PQKEGRRKKR", "PQIERRRKKR", "PQRERRREKR"]),
    (1, "H5", "HP", "H5N1 clade 2.2",
     ["PQGEKRRKKR", "PQGERRRKKR", "PQGEGRRKKR", "PQGDRRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 2.3.1", ["PQRERRRKR"]),
    (1, "H5", "HP", "H5N1 clade 2.3.2",
     ["PQRERRRKR", "PRRERRRKR", "PQREKRRKR", "PQKERRRKR", "PQIERRRRKR",
      "PQRESRRRKR"]),
    (1, "H5", "HP", "H5N1 clade 2.3.3", ["PQRERRRKR"]),
    (1, "H5", "HP", "H5Nx clade 2.3.4",
     ["PLRERRRKR", "PLREKRRKR", "PPREKRRKR", "PLREKRRRKR", "PLRERRRKKR",
      "PLRERIRKKR", "PLGEKRRKR", "PLIEKRRKR", "PLRDKRRKR", "PLRGKRRKR"]),
    (1, "H5", "HP", "H5N1 clade 2-like", ["PQRERRRKKR", "PQRERRKKR"]),
    (1, "H5", "HP", "H5N1 clade 3", ["PQRERRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 4", ["PQRERRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 5", ["PQREIRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 6", ["PQRERRRKKR"]),
    (1, "H5", "HP", "H5N1 clade 7",
     ["PQIEGRRRKR", "PQRGRRRKR", "PQRGRRRKKR", "PQREGGRKKR", "PQREGGRRRKR",
      "PQREREGGRRRKR"]),
    (1, "H5", "HP", "H5N1 clade 9", ["PQRERRRKKR"]),
    (1, "H5", "HP", "H5N2 A/ostrich/SA/AI2114/11 and AI2887/11",
     ["PQRRKKR", "PQRRRKR"]),
    (1, "H5", "HP", "H5N2 A/ostrich/SA/AI1091/06", ["PQREKRRKKR"]),
    (1, "H5", "HP", "H5N1 A/gull/Germany/R882/06", ["PQGERRRKKR"]),
    (1, "H5", "HP", "H5N2 A/chicken/Italy/1485/97", ["PQRRRKKR"]),
    (1, "H5", "HP", "H5N2 A/chicken/Puebla/8623-607/94",
     ["PQRRKRKTR", "PQRKRKRKTR"]),
    (1, "H5", "HP", "H5N2 A/chicken/Puebla/8624-602/94", ["PQRKRKTR"]),
    (1, "H5", "HP", "H5N1 A/turkey/England/50-92/91", ["PQRKRRKTR"]),
    (1, "H5", "HP", "H5N8 A/turkey/Ireland/1378/83", ["PQRKRKKR"]),
    (1, "H5", "HP", "H5N9 A/turkey/Ontario/7732/66", ["PQRRRKKR"]),
    (1, "H5", "HP", "H5N3 A/tern/South Africa/61", ["PQRETRRQKR"]),
    # Table 2: sporadic H7 HPAI viruses
    (2, "H7", "LP", "H7 low pathogenic consensus",
     ["PEIPKGR", "PELPKGK", "PEPPKGR", "PENPKTR", "PESPKTR"]),
    (2, "H7", "HP", "H7N7 Australia 2020 A/chicken/Victoria/20-02865-8",
     ["PEIPGKREKR"]),
    (2, "H7", "HP", "H7N3 USA 2020 A/turkey/South_Carolina/20-010561-003",
     ["PENPKTDRKSRHRRIR"]),
    (2, "H7", "HP", "H7N9 and H7N3 China and Japan 2016-2018",
     ["PEVPKGKRTAR", "PEVPKRKRTAR", "PEVPKGKRIAR", "PEVPKRRRTAR"]),
    (2, "H7", "HP", "H7N9 USA 2017 A/chicken/Tennessee/17-007147-2",
     ["PENPKTDRKSRHRRIR"]),
    (2, "H7", "HP", "H7N7 Italy 2016 A/chicken/Italy/16VIR-1873",
     ["PELPKGRKRR"]),
    (2, "H7", "HP", "H7N8 USA 2016 A/turkey/Indiana/16-001403-1",
     ["PENPKKRKTR"]),
    (2, "H7", "HP", "H7N7 UK 2015 A/chicken/England/26352", ["PEIPRHRKGR"]),
    (2, "H7", "HP", "H7N7 Germany 2015 A/chicken/Germany/AR1386",
     ["PEIPKRKRR"]),
    (2, "H7", "HP", "H7N7 Italy 2013 A/chicken/Italy/13VIR4527_11",
     ["PETPKRRERR"]),
    (2, "H7", "HP", "H7N3 Mexico 2012-2018",
     ["PENPKDRKSRHRRTR", "PENPKDRKNRHRRTR", "PENPKGKKSRHRKTR"]),
    (2, "H7", "HP", "H7N7 Spain 2009 A/chicken/Spain/6279-2",
     ["PELPKGTKPRPRR"]),
    (2, "H7", "HP", "H7N7 UK 2008 A/chicken/England/1158-11406",
     ["PEIPKRKKR"]),
    (2, "H7", "HP", "H7N3 Canada 2007 A/chicken/Saskatchewan/HR-00011",
     ["PENPKTTKPRPRR"]),
    (2, "H7", "HP", "H7N7 North Korea 2005 A/chicken/North Korea/1",
     ["PEIPKGRHRRPKR"]),
    (2, "H7", "HP", "H7N3 Canada 2004 A/chicken/Canada/rv504",
     ["PENPKQAYRKRMTR", "PENPKQAYQKRMTR", "PENPKQAYKKRMTR",
      "PENPKQAYHKRMTR", "PENPKQAHQKRMTR", "PENPRQAYRKRMTR",
      "PENPKQACQKRMTR"]),
    (2, "H7", "HP", "H7N7 Netherlands 2003 A/chicken/Netherlands/219",
     ["PEIPKRRRR"]),
    (2, "H7", "HP", "H7N3 Chile 2002 A/chicken/Chile/4322",
     ["PEKPKTCSPLSRCRETR", "PEKPKTCSPLSRCRKTR"]),
    (2, "H7", "HP", "H7N1 Italy 1999 A/chicken/Italy/444",
     ["PEIPKGSRVRR", "PEIPKGSRMRR", "PEIPKRSRVRR"]),
    (2, "H7", "HP", "H7N4 Australia 1997 A/chicken/New South Wales/2",
     ["PEIPRRRKR", "PEIPRKRKR"]),
    (2, "H7", "HP", "H7N3 Pakistan 1995 A/chicken/Pakistan/447/95 and others",
     ["PETPKRKRKR", "PETPKRRKR", "PETPKRRNR"]),
    (2, "H7", "HP", "H7N3 Australia 1994 A/chicken/Queensland/94",
     ["PEIPRKRKR"]),
    (2, "H7", "HP", "H7N1 USA 1994 A/Pekin_robin/California/30412",
     ["PEIPKRRR"]),
    (2, "H7", "HP", "H7N3 Australia 1992 A/chicken/Victoria/224/92",
     ["PEIPKKKKR", "PEIPKRKKR", "PEIPKKRKKR", "PEIPKKKKKKR"]),
    (2, "H7", "HP", "H7N7 Australia 1985 A/chicken/Victoria/85",
     ["PEIPKKREKR"]),
    (2, "H7", "HP", "H7N7 Germany 1979 A/chicken/Leipzig/79 and geese",
     ["PEIPKKKKR", "PEIPKRKKR", "PEIPKKRKKR", "PEIPKKKKKKR"]),
    (2, "H7", "HP", "H7N7 Australia 1976 A/chicken/Victoria/76",
     ["PEIPKKREKR"]),
    (2, "H7", "HP", "H7N3 England 1963 A/turkey/England/63", ["PETPKRRRR"]),
    # Table 3: unusual 2-3 residue multibasic sites, variable phenotype
    (3, "H5", "LP", "H5 low pathogenic consensus", ["PQRETR"]),
    (3, "H5", "HP", "H5N1 H5N2 H5N9 France 2015 A/chicken/France/150169a/15",
     ["HQRRKR"]),
    (3, "H5", "HP", "H5N2 Taiwan 2012 A/chicken/Taiwan/A1997/12", ["PQRRKR"]),
    (3, "H5", "HP", "H5N2 Taiwan 2008 A/chicken/Taiwan/K703-1/08 "
     "(HP in 6 week old chickens, IVPI 0.89 in 8 week old)", ["PQRKKR"]),
    (3, "H5", "LP", "H5N2 USA 2004 A/chicken/Texas/298313/04 "
     "(declared HP by sequence similarity)", ["PQRKKR"]),
    (3, "H5", "LP", "H5 Taiwan 2003 A/chicken/Taiwan/1209/03", ["PQREKR"]),
    (3, "H5", "LP/HP", "H5N2 USA 1983 A/chicken/PA/1370/83", ["PQKKKR"]),
    (3, "H5", "HP", "H5N1 Scotland 1959 A/chicken/Scotland/59", ["PQRKKR"]),
    (3, "H7", "LP", "H7 low pathogenic consensus", ["PEIPKGR"]),
    (3, "H7", "LP", "H7N4 China 2018 A/chicken/Jiangsu/1/2018", ["PELPKGR"]),
    (3, "H7", "LP", "H7N1 UAE 2004 A/houbara bustard/UAE/2004", ["PELPKRR"]),
    (3, "H7", "HP", "H7N3 Pakistan 1995 A/chicken/Pakistan/16/99/95",
     ["PETPKRRNR"]),
    (3, "H7", "HP", "H7N7 England 1979 A/turkey/England/199/79",
     ["PEIPKKREK"]),
    (3, "H7", "LP", "H7Nx Australia 1976 A/duck/Victoria/76", ["PEIPKKR"]),
]

HEADER = """\
# The cleavage-site motifs listed by OFFLU in "Influenza A Cleavage Sites",
# version 4 January 2022 (https://offlu.org/publications/influenza-a-cleavage-sites-2/),
# which the WOAH Manual (chapter 3.3.4) points to: the residues before the
# cleavage, as the document writes them before "/GLF".
#
# flucut compares the motif it reads from the reads with these: a motif
# identical to one listed as HP is "listed as highly pathogenic"; one
# listed only as LP is "listed as low pathogenic"; a motif found in no
# row is "not listed" and has to be interpreted by a reference
# laboratory (docs/manual/cleavage_site.rst). The same motif may be
# listed twice, with different phenotypes.
#
# Records
#
#   motif       the residues, as written in the document
#     subtype   H5 or H7
#     phenotype LP, HP, or LP/HP where the document lists both
#     table     1 (H5Nx HPAI), 2 (H7 HPAI) or 3 (unusual 2-3 basic residues)
#     source    the virus, clade or group of viruses of the row
#
# Written by studies/offlu_cleavage_motifs/scripts/make_motifs_yaml.py,
# which checks every motif against the text of the document.
"""


def motifs_of_pdf(path):
    """The motifs of each table of the PDF, as a list per table."""
    reader = pypdf.PdfReader(path)
    pages = [p.extract_text() or "" for p in reader.pages]
    # Table 1 from its title on page 2 to the end of page 3, Table 2 on
    # page 4 and the start of page 5, Table 3 from its title on page 5;
    # page 1 only has examples in its text
    table1 = pages[1][pages[1].index("Table 1:"):] + pages[2]
    cut = pages[4].index("Table 3.")
    table2 = pages[3] + pages[4][:cut]
    table3 = pages[4][cut:]
    pattern = re.compile(r"\b([A-Z]{4,20})/GLF")
    return {1: pattern.findall(table1), 2: pattern.findall(table2),
            3: pattern.findall(table3)}


def check(by_table):
    for table in (1, 2, 3):
        listed = collections.Counter(
            m for r in ROWS if r[0] == table for m in r[4])
        found = collections.Counter(by_table[table])
        if listed != found:
            only_listed = listed - found
            only_found = found - listed
            sys.exit(f"Table {table}: listed here and not in the PDF "
                     f"{dict(only_listed)}; in the PDF and not listed "
                     f"{dict(only_found)}")


def write(path):
    with open(path, "w") as out:
        out.write(HEADER)
        for table, subtype, phenotype, label, motifs in ROWS:
            for motif in motifs:
                out.write(f"\n- motif: {motif}\n  subtype: {subtype}\n"
                          f"  phenotype: {phenotype}\n  table: {table}\n"
                          f"  source: {label}\n")


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    by_table = motifs_of_pdf(sys.argv[1])
    check(by_table)
    write(sys.argv[2])
    n = sum(len(r[4]) for r in ROWS)
    print(f"{n} records, {len({m for r in ROWS for m in r[4]})} distinct "
          f"motifs, written to {sys.argv[2]}")


if __name__ == "__main__":
    main()
