"""The parts of the report on flucut read by read: the tables behind
the checks, each shown on request."""

from amplicon_classifier.html import cross_table, fold, note, num, pct, table
from amplicon_classifier.origins import ORIGIN_LABELS, ORIGINS
from amplicon_classifier.report_details import READ_LABELS, UNMAPPED_LABELS

from .agreement import origin_scores, origin_table
from .flucut_names import (CALLS, CT_VALUES, MAPPING_CALLS, SUMMARY_ENDS,
                           UNDETERMINED)

BUCKETS = ["0", "1-2", "3-5", "6-20", ">20", "other reference"]
END_TITLES = (("left", "5′ end (Uni12 side)"),
              ("right", "3′ end (Uni13 side)"))
PRIMER_TAGS = ["fl", "fr", "ff", "none"]


def _share(value: float | None) -> str:
    return pct(value, 1, 2) if value is not None else "–"


# the rows of the scores: each end, then the 3' ends by the primer the
# mapping finds there
SCORE_ROWS = (("origin", "left", "5′ end (Uni12 side)"),
              ("origin", "right", "3′ end (Uni13 side)"),
              ("origin_3p_by_primer", "Uni13", "3′ end, mapping: Uni13"),
              ("origin_3p_by_primer", "Uni12", "3′ end, mapping: Uni12"),
              ("origin_3p_by_primer", "none", "3′ end, mapping: no primer"))


def _scores(f: dict) -> str:
    rows = []
    scored = {key: origin_scores(f.get(key) or {})
              for key in ("origin", "origin_3p_by_primer")}
    for key, end, label in SCORE_ROWS:
        sc = scored[key].get(end)
        if not sc or not sc["compared"]:
            continue
        flucut = ", ".join(f"{c} {n:,}" for c, n in
                           sc["excluded_by_flucut"].items() if n)
        rows.append([label, sc["compared"]] + [
            _share(sc[f"{c}_{m}"]) for c in ("internal", "terminal")
            for m in ("recall", "fpr", "precision")] + [
            _share(sc["not_located_share"]),
            sc["excluded"], _share(sc["excluded_share"]), flucut or "–"])
    return table(["end", "ends classified", "TPR", "FPR", "precision",
                  "TPR", "FPR", "precision", "not located by flucut",
                  "ends", "share", "flucut's calls"], rows,
                 groups=[("", 2), ("internal", 3), ("terminal", 3),
                         ("", 1),
                         ("undetermined by the mapping, excluded", 3)])


def _origin(f: dict) -> str:
    out = [_scores(f)]
    agree = {"terminal": "terminal", "internal": "internal"}
    for end, label in END_TITLES:
        counts = f["origin"].get(end)
        if counts:
            out.append(f"<h4>{label}</h4>" + cross_table(
                "flucut \\ mapping", counts, CALLS,
                [*MAPPING_CALLS, UNDETERMINED], agree))
        primers = f.get("primer", {}).get(end)
        if primers:
            out.append(cross_table("primer: flucut \\ mapping", primers,
                                   PRIMER_TAGS, PRIMER_TAGS,
                                   {t: t for t in PRIMER_TAGS[:3]}))
        internal = f.get("primer_both_internal", {}).get(end)
        if internal:
            out.append(cross_table(
                "primer, ends both call internal: flucut \\ mapping",
                internal, PRIMER_TAGS, PRIMER_TAGS,
                {t: t for t in PRIMER_TAGS[:3]}))
    out.append(note("The ends are paired by their place in the read; the "
                    "side is the mapping's. Primers by flucut's tags: fl "
                    "(Uni12 side, 5′ end), fr (Uni13 side, 3′ end), ff "
                    "(Uni12 side, 3′ end). The 3′ ends are also split by "
                    "the primer the mapping finds there (Uni13, Uni12, "
                    "none). "
                    "TPR, FPR and precision are "
                    "over the ends the mapping classifies; the ends it "
                    "leaves undetermined are excluded and counted "
                    "apart. The mapping has no not-located ends: "
                    "flucut's are given as a share of the ends "
                    "classified, not scored. Other: reads which do not map, "
                    "or in which flucut and the mapping find different "
                    "numbers of amplicons."))
    return fold("Origin of the ends, read by read", *out,
                hint="the call of flucut for each end against the mapping")


def _positions(f: dict) -> str:
    rows = []
    for end, _ in END_TITLES:
        counts = f["position"].get(end, {})
        total = sum(counts.values())
        if total:
            rows.append([end] + [pct(counts.get(b, 0), total, 2)
                                 for b in BUCKETS] + [total])
    if not rows:
        return ""
    return fold(
        "Position of the ends",
        table(["end"] + BUCKETS + ["ends"], rows,
              groups=[("", 1), ("bases between flucut and the mapping, "
                                "of the ends located by both", 6),
                      ("", 1)]),
        hint="distance between the tags ml, mr and the mapping")


def _trimming(f: dict) -> str:
    out = []
    labels = {"internal": "Internally primed ends",
              "terminal": "Terminal ends"}
    for origin in ("internal", "terminal"):
        counts = f["trim"].get(origin)
        if not counts:
            continue
        total = sum(counts.values())
        rows = [[k, v, pct(v, total, 2)] for k, v in
                sorted(counts.items(), key=lambda kv: -kv[1])]
        out.append(f"<h4>{labels[origin]}</h4>" + table(
            ["what flucut removed", "ends", "of these ends"], rows))
    left = f["primer_bases_left"]
    if left:
        total = sum(left.values())
        mean = sum(int(k) * v for k, v in left.items()) / total
        out.append(note(f"Internally primed ends with primer bases left: "
                        f"{num(total)}, {mean:.1f} bases on average."))
    return fold("Bases removed", *out,
                hint="at the ends with a primer, reads with one amplicon")


def _counts(s: dict) -> str:
    said = (s["flucut"]["summary"] or {}).get("reads")
    if not said:
        return ""
    classes, units = s["reads"]["classes"], s["amplicons"]
    primers = units["primers"]
    off = classes.get("offtarget", 0) + classes.get("dimer", 0)
    ends = s["ends"]
    said_ends = s["flucut"]["summary"].get("ends") or {}

    def measured(side: str, kind: str, origin: str) -> int:
        return ends.get(side, {}).get(kind, {}).get(origin, 0)

    rows = [
        ["reads", s["reads"]["total"], said["in"]],
        ["amplicons with both primers", primers.get("2", 0) + off,
         said["both_primers"]],
        ["amplicons with one primer",
         primers.get("1", 0) + classes.get("one_primer", 0),
         said["one_primer"]],
        ["amplicons with no primer",
         primers.get("0", 0) + classes.get("no_primer", 0),
         said["no_primer"]],
        ["primer dimers", classes.get("dimer", 0), said["dimers"]],
        ["reads with several amplicons",
         sum(v for k, v in s["reads"]["amplicons_per_read"].items()
             if k != "1"), said["split"]]]
    for (side, kind), end in SUMMARY_ENDS.items():
        for origin in ("terminal", "internal"):
            rows.append([f"Uni{kind} ends at the {side}, {origin}",
                         measured(side, kind, origin),
                         said_ends.get(end, {}).get(origin)])
    for row in rows:
        a, b = row[1], row[2]
        row.append(pct(b, a) if a and b is not None else "–")
    return fold(
        "Counts of the run",
        table(["", "measured", "flucut", "flucut / measured"], rows),
        note("flucut counts the ends it cannot place apart (unknown); "
             "the mapping places them, so its counts are larger."),
        hint="the counts of the summary of flucut next to those measured")


def _split(f: dict) -> str:
    counts: dict = {}
    for key, n in f["split"].items():
        said, truth = key.split(",")
        counts.setdefault(said, {})[truth] = n

    def label(k: str) -> str:
        return "4 or more" if k == "4" else k

    rows = {label(k): {label(t): n for t, n in v.items()}
            for k, v in counts.items()}
    if not rows:
        return ""
    return fold("Amplicons in a read", cross_table(
        "parts by flucut \\ amplicons by mapping", rows,
        ["1", "2", "3", "4 or more"], ["0", "1", "2", "3", "4 or more"]),
        hint="reads split by flucut against the amplicons mapped")


def _categories(f: dict) -> str:
    if not f["category"]:
        return ""
    by_origin = origin_table(f["category"])
    labels = [label for _, label in ORIGINS[1:] + ORIGINS[:1]]
    origins = {ORIGIN_LABELS[a]: {ORIGIN_LABELS[b]: n for b, n in
                                  row.items()}
               for a, row in by_origin.items()}
    cols = list(CT_VALUES)
    return fold(
        "Read origin, read by read",
        cross_table("flucut \\ mapping", origins, labels, labels,
                    {label: label for label in labels}, rest=False),
        "<h4>By category</h4>",
        cross_table("flucut \\ mapping", f["category"], cols, cols,
                    {c: c for c in cols}),
        note("flucut's categories (tag ct) on both sides, the mapping's "
             "as defined in amplicon-classifier. Other: reads split "
             "differently, or joined to an amplicon which does not map."),
        hint="the origin flucut gives a read against the one measured")


def _rest(f: dict) -> str:
    out = ""
    only = f["sites_only_flucut"]
    if only:
        rows = [[x["reference"], f"{x['end']} (Uni{x['primer']})",
                 x["position"],
                 f"{x['from']}–{x['to']}", x["reads"]] for x in only[:15]]
        out += fold("Sites of flucut which the mapping does not show",
                    table(["reference", "end", "position", "range",
                           "reads"], rows, left=2),
                    hint=f"{len(only)} sites")
    written = f["written"].get("not written", {})
    if written:
        rows = [[UNMAPPED_LABELS.get(k.replace("unmapped: ", ""),
                                     READ_LABELS.get(k, k)), v]
                for k, v in sorted(written.items(), key=lambda kv: -kv[1])]
        out += fold("Reads not written by flucut",
                    table(["what the read is", "reads"], rows),
                    hint=f"{sum(written.values()):,} reads")
    return out


def flucut_details(s: dict) -> str:
    """The tables of the comparison with flucut, each shown on
    request."""
    f = s["flucut"]
    out = ""
    if f["origin"]:
        out += _origin(f) + _positions(f)
        if not f["reads_are_flucut_output"]:
            out += _trimming(f)
    return out + _counts(s) + _split(f) + _categories(f) + _rest(f)
