"""The HTML report of a comparison: first whether flucut agrees with
the mapping, then the reads, the sites and the segments measured next to
what flucut predicts, then the tables behind the checks, shown on
request. What only the mapping shows is in the classifier's report,
linked from the top."""

from html import escape

from amplicon_classifier.html import (badge, card, fold, note, page, pct,
                                      section, stacked_bar, table, terms,
                                      write_page)
from amplicon_classifier.report import (ORIGIN_ORDER, flags, head,
                                        origins_bar, primers_bar,
                                        read_classes_bar, read_numbers,
                                        sites_card, tiles_card)
from amplicon_classifier.report_details import measured_terms
from amplicon_classifier.report_segments import Compared, segments_card

from .agreement import (LIMITS, MIN_CASES, depth_limits, sample_checks,
                        segment_rows)
from .flucut_names import PREDICTED_ORIGIN, WRITTEN_BY_ORIGIN
from .report_agreement import AGREEMENT_LABELS, agreement_section
from .report_compare import flucut_details
from .summary import merge


def _head(s: dict, classifier_report: str) -> str:
    inputs = s["predictions"]["inputs"]
    f = s["flucut"] or {}
    rows = [["classification", inputs["classifier"]],
            ["flucut reads", inputs["flucut_reads"] or (
                "the reads classified" if f.get("reads_are_flucut_output")
                else "none")],
            ["flucut summary", inputs["flucut_summary"] or "none"],
            ["references", inputs["references"]],
            ["IRMA subtypes", inputs["irma"] or "none"]]
    sequencing = (f.get("summary") or {}).get("sequencing") or {}
    rows += [[f"sequencing: {key.replace('_', ' ')}", str(value)]
             for key, value in sequencing.items() if value]
    p = s["predictions"]
    return head(s, "flucut predictions", f"predictions-eval {p['version']}",
                rows, "flucut against the base-by-base mapping of every "
                "read") + note(
        f'What the mapping shows alone: <a href="{escape(classifier_report)}"'
        f">the classifier's report</a>.")


def _read_note(s: dict) -> str:
    """The usual length and quality of the reads, from flucut's
    summary."""
    summary = (s["flucut"] or {}).get("summary") or {}
    lengths = (summary.get("read_lengths") or {}).get("input")
    quality = (summary.get("read_quality") or {}).get("input")
    text = ""
    if lengths:
        text += f", median {lengths['median']:,} b, N50 {lengths['n50']:,}"
    if quality and quality.get("median") is not None:
        text += f", median quality Q{quality['median']:.0f}"
    return text


def _reads_card(s: dict) -> str:
    summary = (s["flucut"] or {}).get("summary") or {}
    said = summary.get("reads") or {}
    parts = [read_classes_bar(s), origins_bar(s)]
    written = summary.get("written_by_category")
    if written:
        parts.append(stacked_bar(
            "Reads by origin, flucut", "reads after splitting",
            [(f"c-{key}", label,
              sum(written.get(n, 0) for n in WRITTEN_BY_ORIGIN[key]))
             for key, label in ORIGIN_ORDER]
            + [("c-nw", "not written", said.get("too_short", 0))]))
    parts.append(primers_bar(s))
    if said:
        parts.append(stacked_bar(
            "Primers found, flucut", "reads after splitting",
            [("c-full", "both", said["both_primers"]),
             ("c-p1", "one", said["one_primer"]),
             ("c-oth", "none", said["no_primer"])]))
    parts.append(read_numbers(s))
    return card("Reads", *parts)


def compared_segments(s: dict) -> dict[str, Compared]:
    """What flucut adds to the strip of each segment."""
    min_depth, fraction = depth_limits(s)
    out = {}
    for row, ref in zip(segment_rows(s), s["references"]):
        cover = s["coverage"][ref["name"]]
        complete = next(c for c in s["complete_amplicons"]
                        if c["reference"] == ref["name"])
        mark = ""
        if row["flucut"] is not None:
            mark = badge(row["status"], AGREEMENT_LABELS[row["status"]])
        text = ""
        if row["ratio"] is not None:
            r = row["correlation"]
            text = note(
                f"depth: flucut {pct(row['ratio'], 1)} of measured, "
                f"{pct(row['difference'], 1)} difference per position"
                + (f", r {r:.3f}" if r is not None else ""))
        out[ref["name"]] = Compared(
            "flucut", row["flucut"], cover.get("predicted"),
            PREDICTED_ORIGIN, complete.get("flucut"), notes=text,
            mark=mark, min_depth=min_depth, complete_fraction=fraction)
    return out


def _complete(s: dict) -> str:
    rows = []
    for c in s["complete_amplicons"]:
        f = c["flucut"] or {}
        rows.append([c["gene"], c["reference_length"], c["amplicons"],
                     c["main_length"], c["short"], c["short_main_length"],
                     f.get("amplicons"), f.get("main_length"),
                     f.get("short"), f.get("short_main_length")])
    return fold("Complete amplicons",
                table(["segment", "reference length"]
                      + ["amplicons", "usual length", "short",
                         "usual short length"] * 2, rows,
                      groups=[("", 2), ("measured", 4), ("flucut", 4)]),
                note("Amplicons with Uni12 at the left and Uni13 at the "
                     "right. Short: under 90% of the reference."),
                hint="number and usual length by segment")


def _terms(s: dict) -> str:
    min_depth, fraction = depth_limits(s)
    return terms(measured_terms(s, min_depth, fraction) + [
        ("predicted, flucut", "What flucut reports without mapping: the "
         "tags of its reads and its summary. Its depth is estimated from "
         "where it locates each read; reads it does not locate are "
         "other."),
        ("confirmed, found", "Confirmed: of the ends flucut calls so, "
         "those the mapping places there. Found: of the ends the mapping "
         "places there, those flucut calls so."),
        ("difference per position", "Mean absolute difference between "
         "the depth of flucut and the depth measured, as a share of the "
         "mean depth measured."),
        ("✓ ! ✕ ·", "Within the limit of the measure, within its wider "
         "limit, outside both; · fewer than "
         f"{MIN_CASES} cases, or nothing to compare. A segment agrees "
         f"when its state is the same and its depth is within "
         f"{LIMITS['depth_ratio'][0]:.0%}.")])


def report_body(s: dict, classifier_report: str) -> list[str]:
    """The parts of the page, from the merged summary (summary.merge())."""
    checks = sample_checks(s)
    min_depth, fraction = depth_limits(s)
    with_reads = bool((s["flucut"] or {}).get("origin"))
    extra = ("flucut reads", lambda site: site["flucut_reads"]) \
        if with_reads else None
    return [
        _head(s, classifier_report),
        agreement_section(s, checks),
        section("sample", "The sample, measured and by flucut",
                flags(s, min_depth, fraction),
                tiles_card(s, _read_note(s)),
                f'<div class="cols">{_reads_card(s)}<div>'
                f'{sites_card(s, extra)}</div></div>',
                segments_card(s, compared_segments(s), "flucut",
                              min_depth=min_depth)),
        section("details", "All numbers", _complete(s),
                flucut_details(s), open_=False),
        _terms(s)]


def write_report(classified: dict, predictions: dict, path: str,
                 classifier_report: str) -> None:
    """Write the HTML report of a comparison; `classifier_report`: the
    path of the classifier's report, relative to the report written."""
    s = merge(classified, predictions)
    write_page(path, page(f"flucut predictions: {s['sample']}",
                          *report_body(s, classifier_report)))
