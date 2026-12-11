# Turn metadata/cleavage_motifs.yaml into the table of the program.
#
# Writes a header with the number of motifs and, for a translation unit
# which defines CLEAVAGE_LISTED_DEFINE, the table itself (see
# cleavage-listed.h). Run by the Makefile; it needs nothing but awk.
#
# Usage: awk -f scripts/metadata-records.awk \
#          -f scripts/cleavage-motifs-table.awk \
#          metadata/cleavage_motifs.yaml > out.h

function phenotype_of(s) {
  if (s == "LP") return "CLEAVAGE_LISTED_LOW"
  if (s == "HP") return "CLEAVAGE_LISTED_HIGH"
  if (s == "LP/HP") return "CLEAVAGE_LISTED_VARIABLE"
  fail("unknown phenotype \"" s "\"")
}

function flush() {
  if (kind == "")
    return
  if (kind != "motif")
    fail("unknown record \"" kind "\"")
  if (name !~ /^[A-Z]+$/)
    fail("the motif \"" name "\" is not residues")
  rows[n] = \
    "  { .aa = " cstr(name) ", .subtype = " cstr(f["subtype"]) \
    ", .phenotype = " phenotype_of(f["phenotype"]) \
    ", .table = " (f["table"] + 0) ",\n    .source = " cstr(f["source"]) \
    " },"
  n++
  kind = ""
  name = ""
  split("", f)
}

BEGIN { n = 0 }

END {
  if (n == 0) fail("no motif in the file")
  print "/* Generated from metadata/cleavage_motifs.yaml by"
  print "   scripts/cleavage-motifs-table.awk. Do not edit: edit the"
  print "   metadata file. */"
  print ""
  print "#ifndef CLEAVAGE_MOTIFS_TABLE_H"
  print "#define CLEAVAGE_MOTIFS_TABLE_H"
  print ""
  print "#define CLEAVAGE_N_LISTED " n
  print ""
  print "#endif"
  print ""
  print "#if defined(CLEAVAGE_LISTED_DEFINE) && \\"
  print "    !defined(CLEAVAGE_LISTED_DEFINED)"
  print "#define CLEAVAGE_LISTED_DEFINED"
  print "static const cleavage_listed_t CLEAVAGE_LISTED[CLEAVAGE_N_LISTED] = {"
  for (i = 0; i < n; i++)
    print rows[i]
  print "};"
  print "#endif"
}
