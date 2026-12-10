"""A small summary of a sample, as amplicon-classifier writes it, for
the tests of the reports (of this package and of the comparison
packages)."""

from amplicon_classifier.subtype import subtype_summary

LENGTH = 400
MEASURED = {"terminal+": [100] * LENGTH, "terminal-": [10] * LENGTH,
            "internal+": [0] * 200 + [40] * 200,
            "deletion": [30] * 100 + [0] * 200 + [30] * 100}


def example_subtype(ha_reads: int = 500, other_h: int = 0) -> dict:
    """The subtype of a sample whose reads map to an H5 and to an N1
    reference; `other_h`: reads on an H7 reference."""
    evidence = [
        {"reference": "ha5", "segment": 4, "sample_reads": ha_reads,
         "matching_bases": 1000 * ha_reads, "chosen": True},
        {"reference": "ha7", "segment": 4, "sample_reads": other_h,
         "matching_bases": 900 * other_h, "chosen": False},
        {"reference": "na1", "segment": 6, "sample_reads": 300,
         "matching_bases": 300000, "chosen": True},
        {"reference": "pb2", "segment": 1, "sample_reads": 900,
         "matching_bases": 900000, "chosen": True}]
    subtypes = {"ha5": "H5N1", "ha7": "H7N9", "na1": "H5N1", "pb2": "H7N9",
                "pb2b": "H5N1"}
    references = [{"name": "pb2", "gene": "PB2", "segment": 1},
                  {"name": "ha5", "gene": "HA", "segment": 4},
                  {"name": "na1", "gene": "NA", "segment": 6}]
    return subtype_summary(evidence, subtypes, references, 20000)


def example_summary(name: str = "one") -> dict:
    """A sample with one segment (HA)."""
    return {
        "version": "0.2", "updated": "2026-01-01T00:00:00+0000",
        "sample": name, "command": "amplicon-classifier ...",
        "inputs": {"reads": ["reads.fastq.gz"],
                   "references": "refs.fasta"},
        "settings": {"primers": [{"name": "Uni12", "sequence": "AGC"}],
                     "max_errors": 2, "terminal_window": 10,
                     "min_deletion": 100, "min_part_length": 150,
                     "min_junction_reads": 20, "length_bin": 10,
                     "short_fraction": 0.9},
        "references": [{
            "name": "r", "gene": "HA", "segment": 4, "length": LENGTH,
            "terminus_12_bases": 12, "terminus_13_bases": 13,
            "adapted_bases": 3, "amplicons": 1100, "identity": 0.98}],
        "reads": {"total": 1200, "bases": 480000,
                  "classes": {"influenza": 1100, "offtarget": 80,
                              "dimer": 20},
                  "amplicons_per_read": {"1": 1090, "2": 10},
                  "junctions": {"amplicons joined end to end": 10},
                  "joined_not_influenza": 4},
        "amplicons": {"total": 1110,
                      "categories": {"terminal+": 800, "terminal-": 80,
                                     "internal+": 100, "deletion": 130},
                      "primers": {"2": 1000, "1": 100, "0": 10},
                      "strand": {"+": 1030, "-": 80}},
        "ends": {"left": {"12": {"terminal": 960, "internal": 100},
                          "none": {"internal": 50}},
                 "right": {"13": {"terminal": 1000, "internal": 2}}},
        "primer_search": {"errors": {"Uni12": {"0": 900, "1": 100}},
                          "before_primer": {"Uni12": [["ACGT", 700],
                                                      ["all", 1000]]},
                          "control": {"at an alignment boundary": {
                              "searched": 1000, "found_each": [1, 2, 4],
                              "found": 2}}},
        "terminal_offsets": {"left": {"0": 950, "5": 10}, "right": {}},
        "internal_sites": [{
            "gene": "HA", "reference": "r", "side": "left", "primer": "12",
            "position": 201, "from": 200, "to": 202, "reads": 95,
            "template": "AGCTATAGCAGG", "mismatches": 2}],
        "internal_sites_total": 1,
        "internal_sites_unlisted": {"max_mismatches": 5, "sites": 3,
                                    "reads": 120},
        "internal_site_spans": [["r", "left", "12", 200, 202]],
        "fragment_ends": [{"reference": "r", "side": "left",
                           "position": 77, "reads": 20}],
        "deletions": [{"reference": "r", "from": 100, "to": 300,
                       "reads": 120}],
        "short_parts": {"min_length": 150, "amplicons": 30, "parts": 30,
                        "between_deletions": 5, "bases": 2850,
                        "by_reference": {"r": {"amplicons": 30, "parts": 30,
                                               "between_deletions": 5,
                                               "bases": 2850}},
                        "clusters": [{"reference": "r", "from": 300,
                                      "to": 390, "reads": 30}]},
        "complete_amplicons": [{
            "reference": "r", "gene": "HA", "reference_length": LENGTH,
            "amplicons": 1000, "main_length": 390, "short": 150,
            "short_main_length": 190,
            "histogram": [0] * 19 + [150] + [0] * 19 + [850]}],
        "subtype": example_subtype(),
        "coverage": {"r": {"measured": MEASURED}},
        "offtarget": [{"share_of_sample": 0.6, "template_length": 150,
                       "representative": "ACGT" * 30,
                       "sampled_reads": 6}],
    }
