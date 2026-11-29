# Reading the report

`irma_report.html` is one self-contained file. It links to the
classifier's report, where the classes of the reads are explained.

**IRMA before and after flucut.**

- *Subtypes*: the one each run assembled (its HA and NA with most
  reads) and the one of the mapping.
- *Reads assembled by IRMA*: for each class of read (by the mapping:
  full template, internally primed, internal deletion, other, several
  amplicons, not mapped), the share each run assembled. A read is
  assembled if it is in a BAM file of the run; a read flucut split
  counts if any of its parts is. Below: the share of the reads
  assembled that IRMA assigned to the segment they map to.
- *Consensus after flucut*: for each segment, the amended consensus of
  the run after against the one before, aligned end to end with affine
  gaps (a deletion is one gap) and with N and mixed-base codes matching
  the bases they stand for: bases substituted, inserted and deleted, and
  the columns where a code or an N appeared or disappeared; the N of
  each.
- *Segments*: the strip of each segment, with the depth IRMA reports
  for each run drawn as a line over the coverage measured, and one line
  for each consensus: its length, the share of the reference it covers,
  its deletions of 100 bases or more, and primers inside it (a
  consensus of joined amplicons). `!` marks a consensus that covers
  under 90% of the reference or has primers inside.

**All numbers** (folded): each consensus on the references, and for each
run the reads at each step of IRMA and the reads assembled by class.
