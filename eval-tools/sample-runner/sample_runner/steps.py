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

import os

from sample_runner.arm_steps import arm_consensus_steps, arm_steps
from sample_runner.irma_recovery import recover as recover_irma
from sample_runner.settings import EVAL_TOOLS, PACKAGE, Settings
from sample_runner.step import (COMMAND, PYTHON, TIME, Step, exists,
                                flucut_finished, q)


def irma_config_path(outdir: str) -> str:
    """IRMA's settings for the runs of <outdir> (written by the runner)."""
    return os.path.join(outdir, "irma_config.sh")


def irma_parameter_file(irma: str, module: str) -> str:
    """The parameter file of an IRMA module (FLU-minion: config/FLU-minion.sh
    of the module FLU; a module without one, FLU: the module's init.sh), where
    the classifier reads the minimum read length of the assembly."""
    modules = os.path.join(os.path.dirname(os.path.abspath(irma)),
                           "IRMA_RES", "modules", module.split("-")[0])
    config = os.path.join(modules, "config", module + ".sh")
    return config if os.path.exists(config) else \
        os.path.join(modules, "init.sh")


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
        # the references the codons are read on: those chosen from the
        # reads (always for paired reads, which the classifier does not
        # handle), or the classification of the sample
        self.from_reads = self.paired or settings.references_from_reads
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
        # optional: IRMA on the 5' terminal reads only, and the positions
        # where it differs from IRMA on flucut's reads, compared elsewhere
        self.irma_full = row.get("irma_full_templates_dir", "")
        self.full_differences = row.get("full_templates_differences_path",
                                        "")

    def _log(self, step: str) -> str:
        return os.path.join(self.logs, f"{step}.log")

    def _irma(self, reads: str, out: str, reads2: str = "") -> str:
        s = self.settings
        where = os.path.dirname(out)
        module = self.row.get("irma_module") or s.irma_module
        reads = " ".join(q(os.path.relpath(r, where))
                         for r in (reads, reads2) if r)
        config = os.path.abspath(irma_config_path(self.outdir))
        return (f"mkdir -p {q(where)} && cd {q(where)} && "
                f"NSLOTS={s.threads['irma']} TMPDIR={q(s.irma_tmpdir)} "
                f"{TIME} {q(s.irma)} {q(module)} "
                f"{reads} {q(os.path.basename(out))} "
                f"--external-config {q(config)}")

    def consensus_pairs(self) -> str:
        """The pairs of IRMA runs compared over all segments: trimming (raw
        reads against the reads of flucut), compared here, and, where the
        dataset gives them, deletion_reads (flucut's reads against its 5'
        terminal reads only), whose changed positions are taken from the
        comparison the dataset names."""
        pairs = [f"trimming={self.irma_raw},{self.irma_flucut}"]
        if self.irma_full and os.path.isdir(self.irma_full) and \
            self.full_differences:
            pairs.append(f"deletion_reads={self.irma_flucut},"
                         f"{self.irma_full},{self.full_differences}")
        return " ".join(q(p) for p in pairs)

    def flucut_step(self, name: str, directory: str,
                    extra: str = "") -> Step:
        """flucut on the raw reads, writing to <directory>; the options of
        the sample (column flucut_options), then <extra>."""
        s = self.settings
        options = " ".join(o for o in (self.row.get("flucut_options", ""),
                                       extra) if o)
        options = f"{options} " if options else ""
        reads = f"{q(self.raw)}" + (f" {q(self.raw2)}" if self.raw2 else "")
        return Step(
            name,
            f"mkdir -p {q(directory)} && "
            f"{TIME} {q(s.flucut)} "
            f"{options}-j {s.threads['flucut']} "
            f"-o {q(directory)} "
            f"-L {q(directory + '/flucut.log')} {reads}",
            self._log(name), f"{directory}/flucut_summary.json",
            flucut_finished,
            before=lambda: s.record_flucut(directory),
            after=lambda: s.check_flucut(directory))

    def irma_step(self, name: str, reads: str, out: str,
                  reads2: str = "") -> Step:
        return Step(name, self._irma(reads, out, reads2), self._log(name),
                    out, exists,
                    lambda out: recover_irma(out, self.settings.irma_tmpdir))

    def _first_steps(self) -> list[Step]:
        r = self.row
        join = f"{q(PACKAGE + '/join_reads.sh')} {q(r['reads_source'])} "
        join_cmd = f"{join}{q(r['reads_1'])} {q(self.raw)}"
        if self.paired:
            join_cmd += f" && {join}{q(r['reads_2'])} {q(self.raw2)}"
        return [
            # flucut first: it is fast and gives the number of reads
            Step("raw_reads", join_cmd, self._log("raw_reads"),
                 self.raw2 or self.raw, exists),
            self.flucut_step("flucut", self.flucut_dir),
            self.irma_step("irma_no_flucut", self.raw, self.irma_raw,
                           self.raw2),
            self.irma_step("irma_flucut", self.flucut_reads,
                           self.irma_flucut, self.flucut_reads2)]

    def _references_step(self) -> Step:
        """The references of the sample (choose-references), chosen from
        all of its raw reads."""
        s = self.settings
        chosen_from = f"-r {q(s.classifier_references)} " \
            if s.classifier_references else ""
        adapt = "--adapt " if s.adapt_references else ""
        reads = " ".join(q(r) for r in (self.raw, self.raw2) if r)
        return Step(
            "references",
            f"{TIME} {PYTHON} "
            f"{q(EVAL_TOOLS + '/amplicon-classifier/choose-references')} -v "
            f"-j {s.threads['classifier']} {chosen_from}{adapt}"
            f"-o {q(self.references)} {reads}",
            self._log("references"),
            f"{self.alignments}/references.json", exists)

    def chosen(self) -> str:
        """The consensus command's option naming the references the
        codons are read on: the classification of the sample, or, for
        paired reads, which the classifier does not handle, the references
        chosen from them."""
        if self.from_reads:
            return f"--references {q(self.references)}"
        return f"--classifier {q(self.classifier + '/classifier_summary.json')}"

    def _mapping_check(self) -> list[Step]:
        """The references of the sample (choose-references) and the
        alignments of its raw reads, kept; amplicon-classifier from them;
        then irma-before-after and predictions-eval on its classification
        (see eval-tools/). Alignments kept and still valid are read, not
        made again."""
        s = self.settings

        def tool(path: str) -> str:
            return f"{TIME} {PYTHON} {q(EVAL_TOOLS + '/' + path)}"
        module = self.row.get("irma_module") or s.irma_module
        classifier = f"{tool('amplicon-classifier/amplicon-classifier')} " \
            f"-v -j {s.threads['classifier']} " \
            f"-r {q(self.references)} --alignments {q(self.alignments)}"
        comparison = self.irma_comparison
        return [
            self._references_step(),
            Step("alignments",
                 f"{classifier} --only-align {q(self.raw)}",
                 self._log("alignments"),
                 f"{self.alignments}/alignments.json", exists),
            Step("classifier",
                 f"{classifier} --irma-config "
                 f"{q(irma_parameter_file(s.irma, module))} "
                 f"-o {q(self.classifier)} -n {q(self.name)} {q(self.raw)}",
                 self._log("classifier"),
                 f"{self.classifier}/classifier_report.html", exists),
            Step("irma_comparison",
                 f"{tool('irma-before-after/irma-before-after')} compare -v "
                 f"-c {q(self.classifier)} -o {q(comparison)} "
                 f"-b {q(self.irma_raw)} -a {q(self.irma_flucut)}",
                 self._log("irma_comparison"),
                 f"{comparison}/irma_report.html", exists),
            Step("predictions",
                 f"{tool('predictions-eval/predictions-eval')} -v "
                 f"-c {q(self.classifier)} -o {q(self.predictions)} "
                 f"-f {q(self.flucut_reads)} -s {q(self.flucut_summary)} "
                 f"-i {q(comparison)}",
                 self._log("predictions"),
                 f"{self.predictions}/predictions_report.html", exists)]

    def _consensus_steps(self) -> list[Step]:
        s = self.settings
        steps = []
        if s.site is not None and not self.from_reads:
            table = f"{self.site_dir}/{s.site.table_name}"
            steps.append(Step(
                "site",
                f"mkdir -p {q(self.site_dir)} && {PYTHON} {q(COMMAND)} "
                f"site -v --sample {q(self.sid)} {q(s.dataset.path)} "
                f"{q(table)} {q('no_flucut=' + self.irma_raw)} "
                f"{q('flucut=' + self.irma_flucut)}",
                self._log("site"), table, exists))
        steps.append(Step(
            "consensus_changes",
            f"{PYTHON} {q(COMMAND)} consensus -v "
            f"--sample {q(self.sid)} {self.chosen()} "
            f"--markers-commit {q(s.markers_commit)} "
            f"--numbering {q(s.residue_numbering)} "
            f"{q(self.consensus_dir)} {self.consensus_pairs()}",
            self._log("consensus_changes"),
            f"{self.consensus_dir}/segments.tsv", exists))
        return steps

    def steps(self) -> list[Step]:
        if self.from_reads:     # no classification (the classifier does
            # not handle paired reads, nor influenza B)
            return self._first_steps() + arm_steps(self) \
                + [self._references_step()] + self._consensus_steps() \
                + arm_consensus_steps(self)
        return self._first_steps() + arm_steps(self) \
            + self._mapping_check() + self._consensus_steps() \
            + arm_consensus_steps(self)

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


def step_names(settings: Settings) -> tuple:
    """Every step a sample can have: those above and, for each arm of
    the settings, flucut_<arm>, irma_<arm> and consensus_<arm>."""
    return STEP_NAMES + tuple(
        f"{kind}_{arm}" for arm in settings.arms
        for kind in ("flucut", "irma", "consensus"))


def needs_raw(step: Step) -> bool:
    """Whether the step reads the raw reads: those above, and the flucut
    run of an arm."""
    return step.name in NEEDS_RAW or step.name.startswith("flucut_")


def steps_to_do(sample: Sample, only: tuple = ()) -> list[Step]:
    """The steps not done, in order (only those named in <only>, if
    given); the raw reads only if a step which reads them is still to
    do."""
    todo = [s for s in sample.steps() if not s.done()
            and (not only or s.name in only)]
    if not any(needs_raw(s) for s in todo):
        todo = [s for s in todo if s.name != "raw_reads"]
    return todo
