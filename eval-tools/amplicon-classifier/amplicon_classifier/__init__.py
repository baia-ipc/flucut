"""Classification of the reads of influenza A amplicon sequencing.

The reads of a sample are mapped base by base to complete segment
references; each amplicon end is classified from the mapping (the primer
at it, terminal or internal), each amplicon by its origin (full
template, internally primed, internal deletion, other), and the coverage
is measured by origin. The per-read table and the summary are the
evidence the comparison packages (predictions-eval, irma-before-after)
read.
"""

__version__ = "0.2"
