"""The HTML report of the IRMA runs of a sample: what each run assembled
of each kind of read, how the consensus changed after flucut, the depth
of each run along each segment, and the tables of each run."""

from html import escape

from amplicon_classifier.html import (card, chips, chip, fold, more, note,
                                      page, pct, section, table, terms,
                                      write_page)
from amplicon_classifier.report import head
from amplicon_classifier.report_details import SHORT_LABELS
from amplicon_classifier.report_segments import Compared, segments_card

KINDS_SHOWN = 6
CHANGE_COLUMNS = [("substitutions", "substituted"),
                  ("inserted_bases", "inserted"),
                  ("deleted_bases", "deleted"),
                  ("code_appeared", "code for a base"),
                  ("code_removed", "base for a code"),
                  ("n_appeared", "N for a base"),
                  ("n_removed", "base for an N")]


def _head(s: dict, irma: dict, classifier_report: str) -> str:
    inputs = irma["inputs"]
    rows = [["classification", inputs["classifier"]],
            ["IRMA before flucut", inputs["before"] or "none"],
            ["IRMA after flucut", ", ".join(inputs["after"]) or "none"]]
    return head(s, "IRMA before and after flucut",
                f"irma-before-after {irma['version']}", rows,
                "IRMA's use of each kind of read, from the classification "
                "of every read") + note(
        f'The classification: <a href="{escape(classifier_report)}">'
        f"the classifier's report</a>.")


def _kinds(runs: list[dict]) -> list[str]:
    """The kinds of reads, most frequent first."""
    totals: dict[str, int] = {}
    for run in runs:
        for kind, counts in run["reads_by_kind"].items():
            totals[kind] = totals.get(kind, 0) + sum(counts.values())
    return sorted(totals, key=lambda kind: -totals[kind])


def _usage_card(runs: list[dict]) -> str:
    """For each kind of read, the share which each IRMA run
    assembled."""
    rows = []
    for kind in _kinds(runs):
        row = [SHORT_LABELS.get(kind, kind)]
        for run in runs:
            counts = run["reads_by_kind"].get(kind, {})
            used, unused = counts.get("True", 0), counts.get("False", 0)
            row += [pct(used, used + unused), used + unused]
        rows.append(row)
    headers = ["what the read is"] + ["assembled", "of reads"] * len(runs)
    groups = [("", 1)] + [(run["label"], 2) for run in runs]
    lines = []
    for run in runs:
        same = run["same_segment"]
        if same:
            lines.append(f"{run['label']}: "
                         f"{pct(same.get('True', 0), sum(same.values()), 2)}"
                         f" of the reads assembled are assigned to the "
                         f"segment they map to")
    return card("Reads assembled by IRMA",
                table(headers, rows[:KINDS_SHOWN], groups=groups),
                more(f"{len(rows) - KINDS_SHOWN} more kinds of reads",
                     table(headers, rows[KINDS_SHOWN:], groups=groups))
                if len(rows) > KINDS_SHOWN else "",
                note(". ".join(lines) + ".") if lines else "")


def _changes_card(irma: dict) -> str:
    """The consensus after flucut against the one before."""
    parts = []
    for label, genes in irma["consensus_changes"].items():
        rows = []
        for gene, c in genes.items():
            if "missing" in c:
                rows.append([gene, f"! no consensus {c['missing']}"]
                            + [None] * (len(CHANGE_COLUMNS) + 2))
                continue
            rows.append([gene, f"{c['length_first']:,} → "
                               f"{c['length_second']:,}"]
                        + [c[key] for key, _ in CHANGE_COLUMNS]
                        + [c["n_first"], c["n_second"]])
        parts.append(f"<h4>{escape(label)}</h4>" + table(
            ["segment", "length"] + [t for _, t in CHANGE_COLUMNS]
            + ["before", "after"], rows,
            groups=[("", 2), ("bases after flucut, against before",
                              len(CHANGE_COLUMNS)), ("N", 2)]))
    if not parts:
        return ""
    return card("Consensus after flucut", *parts, note(
        "The amended consensus of each run, aligned end to end; N and a "
        "mixed-base code match the bases they stand for and are counted "
        "apart."))


def _consensus_notes(ref: dict, runs: list[dict]) -> str:
    """One line for each consensus of IRMA on the strip of a segment."""
    out = []
    for run in runs:
        info = run["segments"].get(ref["name"])
        if info is None:
            continue
        text = (f"{run['label']}: consensus {info['consensus_length']:,} "
                f"b, {pct(info['reference_covered'], ref['length'], 0)} of "
                f"the reference")
        if info["deletions"]:
            text += "; deleted " + ", ".join(
                f"{a}–{b}" for a, b in info["deletions"])
        flagged = info["reference_covered"] < 0.9 * ref["length"]
        if info["primers_inside"]:
            text += f"; {info['primers_inside']} primers inside"
            flagged = True
        out.append(f'<p class="note">{"! " if flagged else ""}'
                   f"{escape(text)}</p>")
    return "".join(out)


def _segments(s: dict, runs: list[dict]) -> str:
    compared = {
        ref["name"]: Compared(
            lines={run["label"]: run["depth"][ref["name"]] for run in runs
                   if ref["name"] in run["depth"]},
            notes=_consensus_notes(ref, runs))
        for ref in s["references"]}
    return segments_card(s, compared, lines=[run["label"] for run in runs])


def _consensus_table(s: dict, runs: list[dict]) -> str:
    rows = []
    for r in s["references"]:
        row = [r["gene"], r["name"], r["length"]]
        for run in runs:
            info = run["segments"].get(r["name"])
            if info is None:
                row.append("! no consensus")
                continue
            text = (f"{info['consensus_length']:,} "
                    f"({pct(info['reference_covered'], r['length'], 0)})")
            if info["deletions"]:
                text += "; deleted " + ", ".join(
                    f"{a}–{b}" for a, b in info["deletions"])
            if info["primers_inside"]:
                text += f"; {info['primers_inside']} primers inside"
            flagged = info["reference_covered"] < 0.9 * r["length"] \
                or info["primers_inside"]
            row.append(("! " if flagged else "") + text)
        rows.append(row)
    return fold(
        "Consensus on the references",
        table(["segment", "reference", "length"]
              + [f"consensus of {run['label']}" for run in runs], rows,
              left=2),
        note("Consensus: its length and the share of the reference it "
             "covers; ! marks one which covers under 90% or has primers "
             "inside (joined amplicons)."),
        hint="each consensus aligned to the reference of its segment")


def _run_tables(runs: list[dict]) -> str:
    out = ""
    for run in runs:
        kinds = []
        for kind, counts in sorted(run["reads_by_kind"].items(),
                                   key=lambda kv: -sum(kv[1].values())):
            used, unused = counts.get("True", 0), counts.get("False", 0)
            kinds.append([SHORT_LABELS.get(kind, kind), used, unused,
                          pct(used, used + unused)])
        module = f" ({run['module']})" if run["module"] else ""
        out += fold(
            f"IRMA run {run['label']}{module}",
            table(["step of IRMA", "reads"],
                  [[k, v] for k, v in run["read_counts"]]),
            table(["what the read is", "assembled", "not assembled",
                   "assembled, of these reads"], kinds),
            hint="reads at each step, reads assembled by kind")
    return out


def write_report(s: dict, irma: dict, path: str,
                 classifier_report: str) -> None:
    """Write the report of the IRMA runs `irma` of the sample whose
    classification is `s`."""
    runs = irma["runs"]
    named = [(run["label"], run["subtype"]) for run in runs] \
        + [("mapping", s["subtype"]["measured"])]
    subtypes = chips(*[chip(f"{label}: {found or 'no subtype'}")
                       for label, found in named])
    body = [_head(s, irma, classifier_report),
            section("irma", "IRMA before and after flucut", subtypes,
                    _usage_card(runs), _changes_card(irma),
                    _segments(s, runs)),
            section("details", "All numbers", _consensus_table(s, runs),
                    _run_tables(runs), open_=False),
            terms([("what the read is", "Its class by the mapping "
                    "(amplicon-classifier): of its one amplicon, several "
                    "amplicons, or a read which does not map."),
                   ("assembled", "The read is in a BAM file of the run; a "
                    "read flucut split counts as assembled if any of its "
                    "parts is."),
                   ("before, after", "IRMA on the reads as sequenced, and "
                    "on the reads flucut wrote.")])]
    write_page(path, page(f"IRMA before and after flucut: {s['sample']}",
                          *body))
