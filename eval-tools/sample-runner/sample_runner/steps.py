"""The steps of one sample, their commands, and when each is done.

A step is done when its finished output exists; it is then never run
again. What "finished" means:
  - raw reads: the joined file (written to a .part file, then renamed);
  - flucut: its summary, written with "running": false at the end;
  - IRMA: its folder (IRMA works in irma_tmpdir and moves the folder
    into place only at its end; a finished run left there because that
    move failed is moved into place instead of running IRMA again, see
    irma_recovery.py);
  - the references chosen for the sample: the record of the choice,
    written after them;
  - the kept alignments: their record, written last, after the BAM and
    its references (each written under a temporary name and renamed);
  - the three packages of the mapping check: their report, written
    after their summary;
  - site, consensus: their tables (segments.tsv last).

Where each step writes: the dataset may name the place, in the column
that belongs to the step (flucut_dir, irma_untrimmed_dir, irma_dir,
alignments_dir, classifier_dir, irma_comparison_dir, predictions_dir,
site_dir, consensus_dir). The references and the alignments share
alignments_dir, so that the BAM and its references stay together.
A step whose place is named writes there, so a run
finds what is already there and does not repeat it, however the
outputs are arranged. A step whose column the dataset does not give
writes under <output-dir>/<sample>/, and the runner works in the
directory holding the output directory, so those paths are relative to
it. Logs go to <output-dir>/logs/<sample>/<step>.log, each command
timed by GNU time.
"""

import json
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass

from sample_runner.irma_recovery import recover as recover_irma
from sample_runner.settings import EVAL_TOOLS, PACKAGE, Settings

COMMAND = os.path.join(os.path.dirname(PACKAGE), "sample-runner")
PYTHON = f"{shlex.quote(sys.executable)} -W ignore"
TIME = "/usr/bin/time -v"
q = shlex.quote    # every path in a command is quoted: it runs in a shell


@dataclass
class Step:
    name: str
    command: str
    log: str
    output: str
    finished: object    # function: whether the output is finished
    recover: object = None  # function: output taken from elsewhere, or ""
    before: object = None   # function run just before the command: "" or
    after: object = None    # after it: a message, which fails the step

    def done(self) -> bool:
        return self.finished(self.output)

    def _hook(self, hook, handle) -> bool:
        """Run <hook>; False (its message written to the log) if it
        reports a problem."""
        try:
            message = hook() if hook else ""
        except OSError as error:
            message = str(error)
        if message:
            handle.write(f"{self.name}: {message}\n")
        return not message

    def run(self) -> bool:
        os.makedirs(os.path.dirname(self.log), exist_ok=True)
        with open(self.log, "w") as handle:
            if not self._hook(self.before, handle):
                return False
            handle.flush()
            code = subprocess.run(self.command, shell=True,
                                  executable="/bin/bash", stdout=handle,
                                  stderr=subprocess.STDOUT).returncode
            if not self._hook(self.after, handle):
                return False
        return code == 0 and self.done()


def _exists(path: str) -> bool:
    return os.path.exists(path)


def _flucut_finished(path: str) -> bool:
    try:
        with open(path) as handle:
            return json.load(handle).get("running") is False
    except (OSError, ValueError):
        return False


def irma_config_path(outdir: str) -> str:
    """IRMA's settings for the runs of <outdir> (written by the runner)."""
    return os.path.join(outdir, "irma_config.sh")


def write_irma_config(outdir: str, settings: Settings) -> None:
    os.makedirs(outdir, exist_ok=True)
    with open(irma_config_path(outdir), "w") as handle:
        handle.write("# IRMA settings of these runs (--external-config): its\n"
                     "# working files go to irma_tmpdir of the dataset file\n"
                     f"TMP={settings.irma_tmpdir}\n")


class Sample:
    """A sample of the dataset, its paths and its commands."""

    def __init__(self, row: dict, settings: Settings, outdir: str):
        self.row, self.settings, self.outdir = row, settings, outdir
        self.sid = row["sample"]
        self.name = self.sid.replace("/", "_")
        self.base = os.path.join(outdir, self.sid)
        self.logs = os.path.join(outdir, "logs", self.sid)
        # paired reads (column reads_2): two files, _1 and _2, kept in
        # step through flucut and IRMA; only these steps run for them
        self.paired = bool(row.get("reads_2"))
        end1, end2 = ("_1", "_2") if self.paired else ("", "")
        self.raw = f"{self.base}/reads/{self.name}{end1}.fastq.gz"
        self.raw2 = f"{self.base}/reads/{self.name}{end2}.fastq.gz" \
            if self.paired else ""
        # a step writes where the dataset says, else under the sample
        self.irma_raw = row.get("irma_untrimmed_dir") or \
            f"{self.base}/irma/{self.name}_IRMA"
        self.flucut_dir = row.get("flucut_dir") or f"{self.base}/flucut"
        self.flucut_reads = f"{self.flucut_dir}/{self.name}{end1}.fastq.gz"
        self.flucut_reads2 = f"{self.flucut_dir}/{self.name}{end2}.fastq.gz" \
            if self.paired else ""
        self.flucut_summary = f"{self.flucut_dir}/flucut_summary.json"
        self.irma_flucut = row.get("irma_dir") or \
            f"{self.base}/irma/{self.name}_flucut_IRMA"
        self.alignments = row.get("alignments_dir") or \
            f"{self.base}/alignments"
        self.references = f"{self.alignments}/references.fasta"
        self.classifier = row.get("classifier_dir") or \
            f"{self.base}/classifier"
        self.irma_comparison = row.get("irma_comparison_dir") or \
            f"{self.base}/irma_comparison"
        self.predictions = row.get("predictions_dir") or \
            f"{self.base}/predictions"
        self.site_dir = row.get("site_dir") or f"{self.base}/site"
        self.consensus_dir = row.get("consensus_dir") or \
            f"{self.base}/consensus"
        # optional: IRMA on the full templates only, and the positions
        # where it differs from IRMA on flucut's reads, compared elsewhere
        self.irma_full = row.get("irma_full_templates_dir", "")
        self.full_differences = row.get("full_templates_differences_path",
                                        "")

    def _log(self, step: str) -> str:
        return os.path.join(self.logs, f"{step}.log")

    def _irma(self, reads: str, out: str, reads2: str = "") -> str:
        s = self.settings
        where = os.path.dirname(out)
        reads = " ".join(q(os.path.relpath(r, where))
                         for r in (reads, reads2) if r)
        config = os.path.abspath(irma_config_path(self.outdir))
        return (f"mkdir -p {q(where)} && cd {q(where)} && "
                f"NSLOTS={s.threads['irma']} TMPDIR={q(s.irma_tmpdir)} "
                f"{TIME} {q(s.irma)} {q(s.irma_module)} "
                f"{reads} {q(os.path.basename(out))} "
                f"--external-config {q(config)}")

    def consensus_pairs(self) -> str:
        """The pairs of IRMA runs compared over all segments: trimming (raw
        reads against the reads of flucut), compared here, and, where the
        dataset gives them, deletion_reads (flucut's reads against its full
        templates only), whose changed positions are taken from the
        comparison the dataset names."""
        pairs = [f"trimming={self.irma_raw},{self.irma_flucut}"]
        if self.irma_full and os.path.isdir(self.irma_full) and \
            self.full_differences:
            pairs.append(f"deletion_reads={self.irma_flucut},"
                         f"{self.irma_full},{self.full_differences}")
        return " ".join(q(p) for p in pairs)

    def _first_steps(self) -> list[Step]:
        s, r = self.settings, self.row
        join = f"{q(PACKAGE + '/join_reads.sh')} {q(r['reads_source'])} "
        join_cmd = f"{join}{q(r['reads_1'])} {q(self.raw)}"
        if self.paired:
            join_cmd += f" && {join}{q(r['reads_2'])} {q(self.raw2)}"
        options = r.get("flucut_options", "")
        options = f"{options} " if options else ""
        return [
            # flucut first: it is fast and gives the number of reads
            Step("raw_reads", join_cmd, self._log("raw_reads"),
                 self.raw2 or self.raw, _exists),
            Step("flucut",
                 f"mkdir -p {q(self.flucut_dir)} && "
                 f"{TIME} {q(s.flucut)} "
                 f"{options}-j {s.threads['flucut']} "
                 f"-o {q(self.flucut_dir)} "
                 f"-L {q(self.flucut_dir + '/flucut.log')} "
                 f"{q(self.raw)}" + (f" {q(self.raw2)}" if self.raw2
                                     else ""),
                 self._log("flucut"), self.flucut_summary, _flucut_finished,
                 before=lambda: s.record_flucut(self.flucut_dir),
                 after=lambda: s.check_flucut(self.flucut_dir)),
            Step("irma_no_flucut",
                 self._irma(self.raw, self.irma_raw, self.raw2),
                 self._log("irma_no_flucut"), self.irma_raw, _exists,
                 lambda out: recover_irma(out, s.irma_tmpdir)),
            Step("irma_flucut", self._irma(self.flucut_reads,
                                           self.irma_flucut,
                                           self.flucut_reads2),
                 self._log("irma_flucut"), self.irma_flucut, _exists,
                 lambda out: recover_irma(out, s.irma_tmpdir))]

    def _mapping_check(self) -> list[Step]:
        """The references of the sample (choose-references) and the
        alignments of its raw reads, kept; amplicon-classifier from them;
        then irma-before-after and predictions-eval on its classification
        (see eval-tools/). Alignments kept and still valid are read, not
        made again."""
        s = self.settings
        chosen_from = f"-r {q(s.classifier_references)} " \
            if s.classifier_references else ""
        adapt = "--adapt " if s.adapt_references else ""

        def tool(path: str) -> str:
            return f"{TIME} {PYTHON} {q(EVAL_TOOLS + '/' + path)}"
        classifier = f"{tool('amplicon-classifier/amplicon-classifier')} " \
            f"-v -j {s.threads['classifier']} " \
            f"-r {q(self.references)} --alignments {q(self.alignments)}"
        comparison = self.irma_comparison
        return [
            Step("references",
                 f"{tool('amplicon-classifier/choose-references')} -v "
                 f"-j {s.threads['classifier']} {chosen_from}{adapt}"
                 f"-o {q(self.references)} {q(self.raw)}",
                 self._log("references"),
                 f"{self.alignments}/references.json", _exists),
            Step("alignments",
                 f"{classifier} --only-align {q(self.raw)}",
                 self._log("alignments"),
                 f"{self.alignments}/alignments.json", _exists),
            Step("classifier",
                 f"{classifier} -o {q(self.classifier)} -n {q(self.name)} "
                 f"{q(self.raw)}",
                 self._log("classifier"),
                 f"{self.classifier}/classifier_report.html", _exists),
            Step("irma_comparison",
                 f"{tool('irma-before-after/irma-before-after')} compare -v "
                 f"-c {q(self.classifier)} -o {q(comparison)} "
                 f"-b {q(self.irma_raw)} -a {q(self.irma_flucut)}",
                 self._log("irma_comparison"),
                 f"{comparison}/irma_report.html", _exists),
            Step("predictions",
                 f"{tool('predictions-eval/predictions-eval')} -v "
                 f"-c {q(self.classifier)} -o {q(self.predictions)} "
                 f"-f {q(self.flucut_reads)} -s {q(self.flucut_summary)} "
                 f"-i {q(comparison)}",
                 self._log("predictions"),
                 f"{self.predictions}/predictions_report.html", _exists)]

    def _consensus_steps(self) -> list[Step]:
        s = self.settings
        steps = []
        if s.site is not None:
            table = f"{self.site_dir}/{s.site.table_name}"
            steps.append(Step(
                "site",
                f"mkdir -p {q(self.site_dir)} && {PYTHON} {q(COMMAND)} "
                f"site -v --sample {q(self.sid)} {q(s.dataset.path)} "
                f"{q(table)} {q('no_flucut=' + self.irma_raw)} "
                f"{q('flucut=' + self.irma_flucut)}",
                self._log("site"), table, _exists))
        steps.append(Step(
            "consensus_changes",
            f"{PYTHON} {q(COMMAND)} consensus -v "
            f"--sample {q(self.sid)} "
            f"--classifier {q(self.classifier + '/classifier_summary.json')} "
            f"--markers-commit {q(s.markers_commit)} "
            f"--numbering {q(s.residue_numbering)} "
            f"{q(self.consensus_dir)} {self.consensus_pairs()}",
            self._log("consensus_changes"),
            f"{self.consensus_dir}/segments.tsv", _exists))
        return steps

    def steps(self) -> list[Step]:
        if self.paired:     # the classifier does not handle paired reads
            return self._first_steps()
        return self._first_steps() + self._mapping_check() \
            + self._consensus_steps()

    def remove_raw_reads(self) -> None:
        """The joined raw reads, once every step using them is done."""
        for path in (self.raw, self.raw2):
            if path and os.path.exists(path):
                os.remove(path)


NEEDS_RAW = {"flucut", "irma_no_flucut", "references", "alignments",
             "classifier"}


STEP_NAMES = ("raw_reads", "flucut", "irma_no_flucut", "irma_flucut",
              "references", "alignments", "classifier", "irma_comparison",
              "predictions", "site", "consensus_changes")


def steps_to_do(sample: Sample, only: tuple = ()) -> list[Step]:
    """The steps not done, in order (only those named in <only>, if
    given); the raw reads only if a step which reads them is still to
    do."""
    todo = [s for s in sample.steps() if not s.done()
            and (not only or s.name in only)]
    if not any(s.name in NEEDS_RAW for s in todo):
        todo = [s for s in todo if s.name != "raw_reads"]
    return todo
