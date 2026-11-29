"""The fixtures of the tests: a small dataset file."""

import os
import sys
import textwrap

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."),
                os.path.join(HERE, "..", "..", "amplicon-classifier")]

SAMPLES = ("sample\treads_source\treads_1\tirma_full_templates_dir\t"
           "full_templates_differences_path\n"
           "runA/barcode01\tporechop\treads/BC01.fastq.gz\t\t\n"
           "runA/barcode02\tminknow_fastq_pass\treads/barcode02\tfull\t"
           "full/differences.tsv\n")


@pytest.fixture
def dataset(tmp_path):
    """A dataset file with two samples and the settings of a site."""
    (tmp_path / "samples.tsv").write_text(SAMPLES)
    (tmp_path / "dataset.yaml").write_text(textwrap.dedent("""\
        name: small
        virus: A
        samples: samples.tsv
        tools:
          flucut: bin/flucut
          irma: /opt/irma/IRMA
        pipeline:
          irma_tmpdir: /scratch
          classifier_references: refs.fasta
          threads: {irma: 2}
          site:
            reference: ref.fasta
            record: R1
            gene: HA
            residue: 4
            motif: [3, 5]
            codons: [AAA, ATA]
            primed_codon: AAA
        """))
    return str(tmp_path / "dataset.yaml")
