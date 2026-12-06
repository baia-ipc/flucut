"""The choice of the references of a sample (the command
choose-references): from a set of complete segment references of several
subtypes, the one closest to the sample for each segment, found by
mapping a sample of the reads to all of them; optionally given the bases
of the sample (adapt_references()), so that the reads align better while
the positions stay those of the reference.

The chosen references are written as a FASTA file, with beside it (same
name, .json) a record of how they were chosen: the set (path and MD5),
the reads, the evidence of the choice, the subtype each candidate names,
whether and by how many bases they were adapted.
"""

import hashlib
import json
import os
import re
import subprocess
import tempfile
from contextlib import closing

import numpy as np

from .mapping import SENSITIVE, minimap2_running, parse_record
from .references import Reference, load_references
from .seqio import fastq_records, write_fasta
from .subtype import subtype_of

CHOICE_READS = 20000    # reads sampled for the choice of the references


# the list of flucut's built-in reference sets, in this repository
REFERENCE_SETS = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "..", "..", "..", "metadata",
                              "references.yaml")


def _set_versions(sets: str) -> dict[str, str]:
    """The version of each built-in set (A, B) of metadata/references.yaml."""
    versions, current = {}, None
    with open(sets) as handle:
        for line in handle:
            match = re.match(r"\s*-?\s*(set|version):\s*(\S+)", line)
            if match and match.group(1) == "set":
                current = match.group(2)
            elif match and current and current not in versions:
                versions[current] = match.group(2)
    return versions


def flucut_references(sets: str = REFERENCE_SETS) -> str:
    """The file of flucut's current built-in references, as flucut finds
    it: $FLUCUT_BUILTIN_REFERENCES, else its cache ($XDG_CACHE_HOME/flucut
    or ~/.cache/flucut), named after the versions of the sets in
    metadata/references.yaml: the influenza A set, or, if flucut has
    cached only the set of both types, that one (its influenza B records
    are left out, see load_references())."""
    given = os.environ.get("FLUCUT_BUILTIN_REFERENCES")
    if given:
        return given
    versions = _set_versions(sets)
    if "A" not in versions:
        raise ValueError(f"{sets}: no version of reference set A")
    cache = os.path.join(os.environ.get("XDG_CACHE_HOME") or
                         os.path.join(os.path.expanduser("~"), ".cache"),
                         "flucut")
    only_a = os.path.join(cache, f"flu-a-references-{versions['A']}.fasta")
    both = os.path.join(cache, f"flu-ab-references-{versions['A']}-"
                               f"{versions.get('B', '')}.fasta")
    return both if not os.path.exists(only_a) and os.path.exists(both) \
        else only_a


def write_read_sample(reads: list[str], path: str, n_reads: int) -> int:
    """Write the first `n_reads` reads of the FASTQ files to a FASTA file
    (for the choice of the references); returns the number written."""
    count = 0
    with open(path, "w") as out:
        for fastq in reads:
            with closing(fastq_records(fastq)) as records:
                for title, seq in records:
                    out.write(f">r{count}\n{seq}\n")
                    count += 1
                    if count >= n_reads:
                        return count
    return count


def choose_references(references: list[Reference], reads: list[str],
                      minimap2: str, threads: int,
                      n_reads: int = CHOICE_READS
                      ) -> tuple[list[Reference], list[dict]]:
    """For each segment, the reference to which a sample of the reads
    maps best (most matching bases); references without a segment number
    are all kept. Returns the chosen references, ordered by segment, and
    the evidence: for each reference with reads, its matching bases."""
    if all(r.segment is None for r in references):
        return references, []
    matches = {r.name: 0 for r in references}
    n_mapped = {r.name: 0 for r in references}
    with tempfile.TemporaryDirectory() as tmp:
        ref_path = os.path.join(tmp, "references.fasta")
        sample_path = os.path.join(tmp, "sample.fasta")
        write_fasta(ref_path, [(r.name, r.seq) for r in references])
        write_read_sample(reads, sample_path, n_reads)
        proc = subprocess.run(
            [minimap2, "-x", "map-ont", "--secondary=no", "-t",
             str(threads), ref_path, sample_path],
            capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        matches[fields[5]] += int(fields[9])
        n_mapped[fields[5]] += 1
    chosen, evidence = [], []
    by_segment: dict[int | None, list[Reference]] = {}
    for ref in references:
        by_segment.setdefault(ref.segment, []).append(ref)
    for segment in sorted(by_segment, key=lambda s: (s is None, s)):
        candidates = by_segment[segment]
        if segment is None:
            chosen.extend(candidates)
            continue
        best = max(candidates, key=lambda r: matches[r.name])
        for ref in candidates:
            if matches[ref.name] > 0:
                evidence.append({"reference": ref.name, "segment": segment,
                                 "sample_reads": n_mapped[ref.name],
                                 "matching_bases": matches[ref.name],
                                 "chosen": ref is best})
        if matches[best.name] > 0:
            chosen.append(best)
    if not chosen:
        raise ValueError("no read of the sample maps to the references")
    return chosen, evidence


# aligned bases at each end of a read left out of the adaptation
ADAPT_SKIP = 20

_BASE_INDEX = np.full(256, 4, dtype=np.int64)
for _i, _base in enumerate("ACGT"):
    _BASE_INDEX[ord(_base)] = _i


def adapt_references(chosen: list[Reference], reads: list[str],
                     minimap2: str, threads: int, n_reads: int = 200000,
                     rounds: int = 4) -> list[Reference]:
    """Give each reference the bases of the sample (see _adapt_once()),
    repeatedly: once the bases around a divergent stretch are those of
    the sample, the reads align into it, and it can be adapted in the
    next round. Stops when a round changes fewer than 3 bases."""
    with tempfile.TemporaryDirectory() as tmp:
        sample_path = os.path.join(tmp, "sample.fasta")
        write_read_sample(reads, sample_path, n_reads)
        for _ in range(rounds):
            before = sum(r.adapted for r in chosen)
            chosen = _adapt_once(chosen, sample_path, minimap2, threads)
            if sum(r.adapted for r in chosen) - before < 3:
                break
    return chosen


def _adapt_once(chosen: list[Reference], sample_path: str, minimap2: str,
                threads: int, min_depth: int = 5) -> list[Reference]:
    """Map a sample of the reads; each position covered by at least
    `min_depth` reads of which more than half agree on a base takes that
    base. Insertions and deletions are not applied, so that the positions
    remain those of the reference. The first and last ADAPT_SKIP aligned
    bases of each read are not counted: the bases under a primer are
    those of the primer, at a terminus and at an internal priming site
    alike, and where most reads start at such a site they would write
    the primer into the reference. The template there is taken from the
    reads which run through the site. The conserved termini are left as
    they are."""
    counts = {r.name: np.zeros((r.length, 5), dtype=np.int64)
              for r in chosen}
    with tempfile.TemporaryDirectory() as tmp:
        ref_path = os.path.join(tmp, "references.fasta")
        write_fasta(ref_path, [(r.name, r.seq) for r in chosen])
        command = [minimap2, "-a", *SENSITIVE, "-t", str(threads), ref_path,
                   sample_path]
        with minimap2_running(command) as proc:
            for line in proc.stdout:
                if line[0] == "@":
                    continue
                _, aln, seq = parse_record(line)
                if aln is None:
                    continue
                codes = _BASE_INDEX[np.frombuffer(seq.encode(),
                                                  dtype=np.uint8)]
                table = counts[aln.ref]
                first, last = aln.qs + ADAPT_SKIP, aln.qe - ADAPT_SKIP
                for q, r, n in zip(aln.bq, aln.br, aln.bl):
                    skip = max(0, first - q)
                    n = min(n, last - q)
                    if skip < n:
                        np.add.at(table, (np.arange(r + skip, r + n),
                                          codes[q + skip:q + n]), 1)
    adapted = []
    for ref in chosen:
        table = counts[ref.name][:, :4]
        depth = table.sum(axis=1)
        major = table.argmax(axis=1)
        sure = (depth >= min_depth) & (table.max(axis=1) * 2 > depth)
        sure[:ref.t12] = False
        if ref.t13:
            sure[-ref.t13:] = False
        bases = np.frombuffer(ref.seq.encode(), dtype=np.uint8).copy()
        new = np.frombuffer(b"ACGT", dtype=np.uint8)[major]
        changed = sure & (new != bases)
        bases[changed] = new[changed]
        adapted.append(Reference(ref.name, ref.description,
                                 bases.tobytes().decode(), ref.segment,
                                 ref.t12, ref.t13,
                                 ref.adapted + int(changed.sum())))
    return adapted


def record_path(fasta: str) -> str:
    """The record of the choice beside the references `fasta`."""
    return os.path.splitext(fasta)[0] + ".json"


def _md5(path: str) -> str:
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def choose_and_write(reference_set: str, reads: list[str], out: str,
                     adapt: bool, minimap2: str, threads: int) -> dict:
    """Choose the references of the sample of `reads` from
    `reference_set`, adapt them if asked, and write them to the FASTA
    `out` with the record of the choice beside it; returns the record."""
    candidates = load_references(reference_set)
    chosen, evidence = choose_references(candidates, reads, minimap2,
                                         threads)
    if adapt:
        chosen = adapt_references(chosen, reads, minimap2, threads)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    write_fasta(out + ".tmp", [(f"{r.name} {r.description}", r.seq)
                               for r in chosen])
    named = {e["reference"] for e in evidence} | {r.name for r in chosen}
    record = {
        "reference_set": {"path": os.path.abspath(reference_set),
                          "md5": _md5(reference_set)},
        "reads": [{"path": os.path.abspath(r), "bytes": os.path.getsize(r)}
                  for r in reads],
        "sampled_reads": CHOICE_READS, "adapted": adapt,
        "references": [{"name": r.name, "segment": r.segment,
                        "adapted_bases": r.adapted} for r in chosen],
        "reference_choice": evidence,
        "subtypes": {r.name: subtype_of(r.description) for r in candidates
                     if r.name in named}}
    with open(record_path(out) + ".tmp", "w") as handle:
        json.dump(record, handle, indent=1)
    os.replace(out + ".tmp", out)
    os.replace(record_path(out) + ".tmp", record_path(out))
    return record


def read_choice(fasta: str) -> dict | None:
    """The record of the choice of the references `fasta`, if there is
    one beside it."""
    path = record_path(fasta)
    if not os.path.exists(path):
        return None
    with open(path) as handle:
        return json.load(handle)
