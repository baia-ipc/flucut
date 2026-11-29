"""Evaluation of flucut's predictions for influenza A amplicon samples.

flucut classifies reads from short probes, without mapping. Its
predictions - the origin of each read end, the class of each read, the
internal priming sites, the coverage by read origin, the subtype - are
compared with the classification of the same reads from their mapping
(amplicon-classifier) and with the subtype IRMA assembled
(irma-before-after).
"""

__version__ = "0.2"
