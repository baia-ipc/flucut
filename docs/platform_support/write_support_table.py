#!/usr/bin/env python3
"""Write the platform support table of the manual (docs/manual/
platform_support.rst, between MATRIX START and END, and
platform_support_table.rst beside this script) from the records of
platform_support.yaml."""
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parent
DATA = yaml.safe_load((ROOT / "platform_support.yaml").read_text())
OUT = ROOT / "platform_support_table.rst"
MANUAL = ROOT.parent / "code/docs/manual/platform_support.rst"
rows = [
    ("Detection and defaults", "detection"),
    ("Scheme selection", "scheme"),
    ("Read handling and categories", "trimming"),
    ("Nine amino-acid markers", "markers"),
    ("HA cleavage site", "cleavage"),
    ("Subtype or lineage", "subtype"),
    ("Evidence and tested datasets", "tests"),
]
columns = ["nanopore_influenza_a", "nanopore_influenza_b",
           "illumina_influenza_a", "illumina_influenza_b"]
labels = ["Nanopore / influenza A", "Nanopore / influenza B",
          "Illumina / influenza A", "Illumina / influenza B"]
lines = [".. list-table::", "   :header-rows: 1", "   :widths: 14 22 22 22 22", "",
         "   * - Capability"]
for label in labels:
    lines.append(f"     - {label}")
for title, key in rows:
    lines.extend(["   * - " + title])
    for col in columns:
        lines.append("     - " + str(DATA["cells"][col][key]))
table = "\n".join(lines) + "\n"
OUT.write_text(table)
manual = MANUAL.read_text()
start = ".. MATRIX START\n"
end = ".. MATRIX END"
left = manual.index(start) + len(start)
right = manual.index(end, left)
MANUAL.write_text(manual[:left] + table + manual[right:])
