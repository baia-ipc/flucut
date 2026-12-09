"""The settings of sample-runner: the `pipeline:` section of the dataset
file.

The dataset file (dataset.yaml, dataset.py) names the samples, the
programs of this machine (`tools:`) and, in `pipeline:`, how the samples
are processed. Paths are absolute
or relative to the directory of dataset.yaml.

  tools:
    flucut: /path/to/flucut          # optional: a pinned flucut program
                                     # (default: bin/flucut of this
                                     # repository, as built by make)
    irma: /path/to/IRMA
  pipeline:
    irma_module: FLU-minion          # default FLU-minion
    irma_tmpdir: /dev/shm            # where IRMA works (default /dev/shm)
    classifier_references: refs.fa   # optional: the set each sample's
                                     # references are chosen from
                                     # (choose-references -r; default:
                                     # flucut's current built-in set)
    adapt_references: true           # optional: choose-references --adapt
    references_from_reads: false     # optional: true: no classification;
                                     # the codons are read on the
                                     # references chosen from the reads
                                     # (always so for paired reads)
    markers_commit: HEAD             # commit of metadata/markers.yaml
    residue_numbering: refs.fa       # optional: the records the residues
                                     # of the consensus changes are
                                     # numbered on (numbering.py)
    threads: {flucut: 8, irma: 6, classifier: 8}
    arms:                            # flucut run again with other options,
      internal-primers-only:         # name: the options added to flucut
        --internal-primers remove --deletions keep ...   # (arm_steps.py)
    site:                            # the codon read in every IRMA run
      reference: h5_reference.fasta
      record: QB222559.1
      gene: HA
      residue: 351
      motif: [346, 352]              # optional
      codons: [AAA, ATA]             # optional: counted apart
      primed_codon: AAA              # optional
      primer_window: 8               # optional
      contig: A_HA_H5                # optional: taken first if several

The reference files (classifier_references, residue_numbering,
site: reference) lie in the data tree: a relative path is read from its
root, as the path columns of the samples (dataset.py).
"""

import os
from dataclasses import dataclass, field

from sample_runner.codon_site import SiteSpec
from sample_runner.dataset import Dataset, DatasetError
from sample_runner.flucut_build import (check_record, program_of,
                                        write_record)

PACKAGE = os.path.dirname(os.path.abspath(__file__))
EVAL_TOOLS = os.path.dirname(os.path.dirname(PACKAGE))

THREADS = {"flucut": 8, "irma": 6, "classifier": 8}


@dataclass
class Settings:
    dataset: Dataset
    flucut: str
    irma: str
    irma_module: str = "FLU-minion"
    irma_tmpdir: str = "/dev/shm"
    classifier_references: str = ""
    residue_numbering: str = ""
    adapt_references: bool = True
    references_from_reads: bool = False
    markers_commit: str = "HEAD"
    threads: dict = field(default_factory=lambda: dict(THREADS))
    site: SiteSpec | None = None
    # the arms: name -> the flucut options of the run (arm_steps.py)
    arms: dict = field(default_factory=dict)
    # arm -> the gap columns in a row from which its comparison with the
    # raw reads counts a difference as a long gap (default: LONG_INDEL)
    long_indel: dict = field(default_factory=dict)

    def record_flucut(self, directory: str) -> str:
        """Write the record of the flucut build, as it is now, to
        <directory>/flucut_build.json; "" or a message."""
        return write_record(self.flucut, self.dataset, directory)

    def check_flucut(self, directory: str) -> str:
        """"" if flucut is still the program recorded in <directory>."""
        return check_record(self.flucut, directory)


def _site(ds: Dataset, given: dict | None) -> SiteSpec | None:
    if not given:
        return None
    for key in ("reference", "record", "gene", "residue"):
        if key not in given:
            raise DatasetError(f"{ds.path}: pipeline: site: no '{key}'")
    motif = given.get("motif")
    return SiteSpec(
        reference=ds.in_data(given["reference"]),
        record=str(given["record"]), gene=str(given["gene"]),
        residue=int(given["residue"]),
        motif=tuple(int(m) for m in motif) if motif else None,
        codons=[str(c).upper() for c in given.get("codons", [])],
        primed_codon=str(given.get("primed_codon", "")).upper(),
        primer_window=int(given.get("primer_window", 8)),
        contig=str(given.get("contig", "")), virus=ds.virus)


def long_indel_of(pipeline: dict) -> dict:
    """arm -> its long-gap limit, from the pipeline section of a dataset
    file."""
    return {str(k): int(v)
            for k, v in (pipeline.get("long_indel") or {}).items()}


def long_indel_limits(path: str) -> dict:
    """The same, from the dataset file <path>, without the checks of
    load_settings (for programs that only compare consensus sequences)."""
    return long_indel_of(Dataset(path).meta.get("pipeline") or {})


def load_settings(path: str) -> Settings:
    """The settings of the dataset file <path>; DatasetError if a program
    is missing."""
    ds = Dataset(path)
    ds.require(["reads_source", "reads_1"])
    given = ds.meta.get("pipeline") or {}
    return Settings(
        dataset=ds, flucut=program_of(ds),
        irma=ds.tool("irma"),
        irma_module=str(given.get("irma_module", "FLU-minion")),
        irma_tmpdir=str(given.get("irma_tmpdir", "/dev/shm")),
        markers_commit=str(given.get("markers_commit", "HEAD")),
        threads=THREADS | (given.get("threads") or {}),
        classifier_references=ds.in_data(
            given.get("classifier_references", "")),
        residue_numbering=ds.in_data(given.get("residue_numbering", "")),
        adapt_references=bool(given.get("adapt_references", True)),
        references_from_reads=bool(given.get("references_from_reads", False)),
        site=_site(ds, given.get("site")),
        arms={str(k): str(v) for k, v in (given.get("arms") or {}).items()},
        long_indel=long_indel_of(given))
