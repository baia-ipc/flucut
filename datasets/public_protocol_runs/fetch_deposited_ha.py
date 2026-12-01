#!/usr/bin/env python3
"""Fetch the deposited HA (segment 4) record of each run of this dataset.

For every sequencing run of samples.tsv, this script asks the public archives
which consensus sequence the depositing laboratory published for the same
biological sample:

  run accession  --ENA portal API-->  BioSample
  BioSample      --NCBI nuccore-->    influenza A segment 4 (HA) record

Each distinct HA record is downloaded once as FASTA into deposited_ha/, and
what was found is written into the columns biosample, strain, ha_accession,
deposited_ha_path and deposited_ha_note of samples.tsv.  Records already on
disk are not fetched again, so the script can be run again safely.  Every
query it issues is written to the log, and all output is sorted, so two runs
give the same files.

Usage:
    ./fetch_deposited_ha.py

Nothing is taken from the literature: the strain names used for checking come
from the database records themselves.
"""

from __future__ import annotations

import csv
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

BASE = Path(__file__).resolve().parent
SAMPLES = BASE / "samples.tsv"
RECORD_DIR = BASE / "deposited_ha"
LOG = BASE / "fetch_deposited_ha.log"

ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
PAUSE = 1.0  # seconds between NCBI requests

# the columns of samples.tsv this script fills in
COLUMNS = ["biosample", "strain", "ha_accession", "deposited_ha_path",
           "deposited_ha_note"]

log_lines: list[str] = []


def log(message: str) -> None:
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    log_lines.append(f"{stamp}\t{message}")
    print(message, file=sys.stderr)


def get(url: str, params: dict[str, str], pause: float = 0.0) -> str:
    full = f"{url}?{urllib.parse.urlencode(params)}"
    log(f"GET {full}")
    with urllib.request.urlopen(full, timeout=120) as response:
        body = response.read().decode("utf-8")
    if pause:
        time.sleep(pause)
    return body


def read_runs() -> tuple[list[str], list[dict[str, str]]]:
    """The columns and the rows of samples.tsv, sorted by sample."""
    with SAMPLES.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = list(reader.fieldnames or [])
        rows = list(reader)
    for column in COLUMNS:
        if column not in columns:
            columns.append(column)
    return columns, sorted(rows, key=lambda r: r["sample"])


def ena_run_samples(projects: list[str]) -> dict[str, dict[str, str]]:
    """run accession -> BioSample and sample alias, from the ENA portal."""
    table: dict[str, dict[str, str]] = {}
    for project in sorted(projects):
        text = get(
            ENA,
            {
                "accession": project,
                "result": "read_run",
                "fields": "run_accession,sample_accession,sample_alias",
                "format": "tsv",
            },
        )
        for row in csv.DictReader(text.splitlines(), delimiter="\t"):
            table[row["run_accession"]] = {
                "biosample": row["sample_accession"],
                "alias": row["sample_alias"],
            }
    return table


def nuccore_uids(biosample: str) -> list[str]:
    """Nucleotide records deposited under this BioSample."""
    import json

    text = get(
        f"{EUTILS}/esearch.fcgi",
        {
            "db": "nuccore",
            "term": f"{biosample}[BioSample]",
            "retmode": "json",
            "retmax": "100",
        },
        pause=PAUSE,
    )
    return json.loads(text)["esearchresult"].get("idlist", [])


def segment4(uids: list[str]) -> tuple[str, str, str] | None:
    """Pick the segment 4 (HA) record: (accession, length, definition)."""
    import json

    text = get(
        f"{EUTILS}/esummary.fcgi",
        {"db": "nuccore", "id": ",".join(uids), "retmode": "json"},
        pause=PAUSE,
    )
    result = json.loads(text)["result"]
    hits = []
    for uid in result["uids"]:
        record = result[uid]
        title = record["title"]
        if "segment 4" in title and "hemagglutinin" in title:
            hits.append((record["accessionversion"], str(record["slen"]), title))
    if len(hits) != 1:
        return None
    return hits[0]


def strain_from_title(title: str) -> str:
    """The strain name GenBank gives between the first parentheses."""
    start = title.find("(")
    if start < 0:
        return ""
    depth = 0
    for index in range(start, len(title)):
        if title[index] == "(":
            depth += 1
        elif title[index] == ")":
            depth -= 1
            if depth == 0:
                return title[start + 1 : index]
    return ""



def fetch_fasta(accession: str) -> Path:
    path = RECORD_DIR / f"{accession}.fasta"
    if path.exists() and path.stat().st_size > 0:
        log(f"already on disk, not fetched again: {path.name}")
        return path
    text = get(
        f"{EUTILS}/efetch.fcgi",
        {
            "db": "nuccore",
            "id": accession,
            "rettype": "fasta",
            "retmode": "text",
        },
        pause=PAUSE,
    )
    if not text.startswith(">"):
        raise RuntimeError(f"{accession}: no FASTA returned")
    path.write_text(text.strip() + "\n")
    return path


def main() -> int:
    RECORD_DIR.mkdir(parents=True, exist_ok=True)
    columns, rows = read_runs()
    log(f"{len(rows)} runs in {SAMPLES}")

    samples = ena_run_samples(sorted({r["project"] for r in rows}))

    # One lookup per BioSample, not per run: several runs share a sample.
    per_sample: dict[str, tuple[str, str, str] | None] = {}
    found = 0

    for row in rows:
        meta = samples.get(row["sample"])
        if meta is None:
            row.update(
                {
                    "biosample": "",
                    "strain": "",
                    "ha_accession": "",
                    "deposited_ha_path": "",
                    "deposited_ha_note":
                        "run not found in the ENA report for its project",
                }
            )
            continue

        biosample = meta["biosample"]
        if biosample not in per_sample:
            uids = nuccore_uids(biosample)
            per_sample[biosample] = segment4(uids) if uids else None

        hit = per_sample[biosample]
        if hit is None:
            row.update(
                {
                    "biosample": biosample,
                    "strain": meta["alias"],
                    "ha_accession": "",
                    "deposited_ha_path": "",
                    "deposited_ha_note":
                        "no nucleotide record deposited for this BioSample",
                }
            )
            continue

        accession, _length, title = hit
        fetch_fasta(accession)
        strain = strain_from_title(title)
        note = ""
        if meta["alias"] and meta["alias"] not in strain:
            note = (
                f"sample alias {meta['alias']} is not contained in the "
                f"deposited strain name {strain}"
            )
        row.update(
            {
                "biosample": biosample,
                "strain": strain,
                "ha_accession": accession,
                "deposited_ha_path": f"deposited_ha/{accession}.fasta",
                "deposited_ha_note": note,
            }
        )
        found += 1

    with SAMPLES.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    log(f"wrote {SAMPLES} ({len(rows)} rows)")
    log(f"{found} of {len(rows)} runs matched a deposited HA record")

    LOG.write_text("\n".join(log_lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
