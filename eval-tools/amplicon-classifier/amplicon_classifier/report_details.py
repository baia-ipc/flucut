"""The tables of the report with every number measured, each shown on
request, and the terms of the report."""

from .html import fold, note, pct, table, terms
from .origins import MEASURED_ORIGIN, ORIGIN_LABELS
from .report_segments import COMPLETE_FRACTION, MIN_DEPTH

# flucut's categories, as the mapping defines them
CATEGORY_LABELS = {
    "terminal_5p": "primer at the 5′ end, at the terminus",
    "internal_5p": "primer at the 5′ end, inside the segment",
    "internal_3p": "primer at the 3′ end inside the segment, the 5′ end "
                   "not",
    "deletion": "internal deletion",
    "fragment": "no primer at the 5′ end",
    "unplaced_amplicon": "not mapped, two primers, the length of a "
                         "segment",
    "unplaced_fragment": "not mapped, other"}
# a read: its one amplicon, several, or a read which does not map
READ_LABELS = dict(CATEGORY_LABELS)
READ_LABELS.update({"several": "several amplicons in the read"})
# what the primers of a read which does not map say
UNMAPPED_LABELS = {"dimer": "primer dimer",
                   "offtarget": "other amplicon, not mapped",
                   "one_primer": "not mapped, one primer",
                   "no_primer": "not mapped, no primer"}
# the same, in few words
SHORT_LABELS = dict(READ_LABELS)
SHORT_LABELS.update(UNMAPPED_LABELS)
SHORT_LABELS.update({
    "terminal_5p": "5′ terminal",
    "internal_5p": "internally primed at the 5′ end",
    "internal_3p": "internally primed at the 3′ end",
    "fragment": "fragment"})
SITES_LISTED = 40


def _references(s: dict) -> str:
    rows = [[r["gene"], r["name"], r["length"],
             f"{r['terminus_12_bases']} / {r['terminus_13_bases']}",
             r["adapted_bases"], r["amplicons"],
             pct(r["identity"], 1, 2) if r["identity"] else "–"]
            for r in s["references"]]
    return fold(
        "References",
        table(["segment", "reference", "length", "terminus bases 12 / 13",
               "bases of the sample", "amplicons", "read identity"], rows,
              left=2),
        note("Bases of the sample: bases of the reference replaced by "
             "those of most reads before the mapping."),
        hint="the reference of each segment")


def _ends(s: dict) -> str:
    rows = []
    for side in ("left", "right"):
        for kind, label in (("12", "Uni12 primer"), ("13", "Uni13 primer"),
                            ("none", "no primer")):
            counts = s["ends"].get(side, {}).get(kind, {})
            total = sum(counts.values())
            if total:
                rows.append([f"{side} ({'start' if side == 'left' else 'end'}"
                             f" of the segment)", label,
                             counts.get("terminal", 0),
                             counts.get("internal", 0),
                             counts.get("undetermined", 0), total])
    offsets = s["terminal_offsets"]
    exact = {side: pct(sum(v for k, v in offsets.get(side, {}).items()
                           if abs(int(k)) <= 2),
                       sum(offsets.get(side, {}).values()))
             for side in ("left", "right")}
    return fold(
        "Ends of the amplicons",
        table(["end", "primer", "terminal", "internal", "undetermined",
               "total"], rows,
              left=2),
        note(f"Terminal ends within 2 bases of the terminus: left "
             f"{exact['left']}, right {exact['right']}."),
        _three_prime_errors(s),
        hint="terminal or internal, by primer")


def _three_prime_errors(s: dict) -> str:
    """The 3' ends with a primer by primer, class and primer errors."""
    errors = s.get("end_errors", {}).get("right", {})
    columns = sorted({int(e) for by_origin in errors.values()
                      for by_error in by_origin.values() for e in by_error})
    rows = []
    for primer in ("Uni13", "Uni12"):
        for origin in ("terminal", "internal", "undetermined"):
            counts = errors.get(primer, {}).get(origin, {})
            if counts:
                rows.append([primer, origin] + [
                    counts.get(str(e), 0) for e in columns] +
                    [sum(counts.values())])
    if not rows:
        return ""
    return table(["primer", "3′ end", *(f"{e} errors" for e in columns),
                  "total"], rows, left=2)


def _primer_search(s: dict) -> str:
    search = s["primer_search"]
    error_rows = []
    for name, errors in search["errors"].items():
        total = sum(errors.values())
        error_rows.append([name] + [pct(errors.get(str(e), 0), total)
                                    for e in range(5)] + [total])
    control_rows = [[context, c["searched"],
                     ", ".join(f"{n:,}" for n in c["found_each"]),
                     pct(c["found"], c["searched"], 2)]
                    for context, c in search["control"].items()]
    before = []
    for name, tails in search.get("before_primer", {}).items():
        total = tails[-1][1]
        before += [[name, (seq, "seq"), pct(n, total)]
                   for seq, n in tails[:-1][:3]]
    return fold(
        "Primer search",
        table(["primer", "0", "1", "2", "3", "4", "found"],
              error_rows, groups=[("", 1), ("errors, of the primers found",
                                            5), ("", 1)]),
        table(["control search", "searched", "found by each control",
               "rate"], control_rows),
        note("Controls: the bases of each primer in another order, "
             "searched at the same places; their hits are chance "
             "matches. The rate is that of the middle one of three."),
        table(["primer", "bases before it", "of the primers found"],
              before),
        hint="errors, chance matches, bases before the primers")


def _unlisted(u: dict) -> str:
    """What the sites left out of the table are, as a sentence."""
    if u["max_mismatches"] is None:
        return "Every site is listed, including those where the primer " \
               "cannot have annealed."
    return (f"{u['sites']:,} further sites ({u['reads']:,} reads) are not "
            f"listed: their template differs from the primer at more than "
            f"{u['max_mismatches']} bases, so the primer cannot have "
            "annealed there (often a deletion junction, one flank too "
            "short to align).")


def _sites(s: dict) -> str:
    sites = s["internal_sites"]
    if not sites:
        return ""
    rows = []
    for site in sites[:SITES_LISTED]:
        row = [site["gene"], site["reference"], site["side"],
               "Uni" + site["primer"], site["position"],
               f"{site['from']}–{site['to']}", site["reads"],
               (site["template"], "seq"),
               site["mismatches"] if site["mismatches"] >= 0 else None]
        rows.append(row)
    headers = ["segment", "reference", "end", "primer", "position",
               "range", "reads", "template under the primer",
               "mismatches"]
    return fold(
        "Internal priming sites", table(headers, rows, left=4),
        note("Ends with a primer inside a segment, at most 5 bases apart. "
             "Template: the reference where the primer annealed; "
             "mismatches: with the conserved terminus of the primer. "
             + _unlisted(s["internal_sites_unlisted"])),
        hint=f"the largest of {s['internal_sites_total']:,}, with the "
             f"template under the primer")


def _complete(s: dict) -> str:
    rows = [[c["gene"], c["reference_length"], c["amplicons"],
             c["main_length"], c["short"], c["short_main_length"]]
            for c in s["complete_amplicons"]]
    return fold("Complete amplicons",
                table(["segment", "reference length", "amplicons",
                       "usual length", "short", "usual short length"], rows),
                note("Amplicons with Uni12 at the left and Uni13 at the "
                     "right. Short: under 90% of the reference."),
                hint="number and usual length by segment")


def _categories(s: dict) -> str:
    counts = {**s["amplicons"]["categories"],
              **s["amplicons"].get("unplaced", {})}
    total = sum(counts.values())
    rows = [[key, CATEGORY_LABELS[key], ORIGIN_LABELS[MEASURED_ORIGIN[key]],
             counts.get(key, 0), pct(counts.get(key, 0), total)]
            for key in CATEGORY_LABELS]
    return fold("Amplicons by category",
                table(["category", "meaning", "origin", "amplicons",
                       "of amplicons and reads not mapped"], rows, left=3),
                note("flucut's categories (its tag ct), as the mapping "
                     "defines them; a read which does not map is one "
                     "amplicon here."),
                hint="the categories behind the four origins")


def _other(s: dict) -> str:
    genes = {r["name"]: r["gene"] for r in s["references"]}
    out = []
    if s["deletions"]:
        rows = [[genes[d["reference"]], f"{d['from'] + 1}–{d['to']}",
                 d["to"] - d["from"], d["reads"]]
                for d in s["deletions"][:20]]
        out.append(fold(
            "Internal deletions",
            table(["segment", "deleted", "bases", "amplicons"], rows),
            hint="the 20 most frequent, positions in bins of 10"))
    short = s["short_parts"]
    if short and short["parts"]:
        rows = [[genes[name], v["amplicons"], v["parts"],
                 v["between_deletions"], v["bases"]]
                for name, v in short["by_reference"].items()]
        out.append(fold(
            "Short parts of cut reads",
            table(["segment", "amplicons", "parts", "between deletions",
                   "bases"], rows),
            hint=f"parts shorter than {short['min_length']} bases when a "
                 "read is cut at its deletions"))
    if s["fragment_ends"]:
        rows = [[genes[d["reference"]], d["side"], d["position"],
                 d["reads"]] for d in s["fragment_ends"][:15]]
        out.append(fold(
            "Ends without a primer",
            table(["segment", "end", "position", "amplicons"], rows),
            hint="the positions where most amplicons end without one"))
    if s["offtarget"]:
        rows = [[i, pct(c["share_of_sample"], 1), c["template_length"],
                 (c["representative"][:90] + ("…" if len(
                     c["representative"]) > 90 else ""), "seq")]
                for i, c in enumerate(s["offtarget"], 1)]
        out.append(fold(
            "Amplicons which are not influenza",
            table(["group", "of these reads", "template length",
                   "sequence"], rows),
            note("Reads which do not map but begin with Uni12, grouped "
                 "by their first bases; complete sequences in "
                 "offtarget_amplicons.fasta."),
            hint="grouped, with a sequence to search in a database"))
    return "".join(out)


def measured_details(s: dict) -> str:
    return (_references(s) + _ends(s) + _primer_search(s) + _sites(s)
            + _complete(s) + _categories(s) + _other(s))


TERMS = [
    ("measured", "From the base-by-base mapping of every read to the "
     "reference of each segment."),
    ("amplicon", "A part of a read which maps to a segment; a read can "
     "hold several, joined end to end."),
    ("left, right end", "The start and the end of the plus strand of the "
     "segment; Uni12 is expected at the left (5′), Uni13 at the right "
     "(3′)."),
    ("5′ terminal", "A primer at the 5′ end, at the terminus; the 3′ end "
     "may be missing."),
    ("internally primed", "A primer inside the segment, at the 5′ end or, "
     "with the 5′ end at the terminus, at the 3′ end."),
    ("other", "No primer at the 5′ end."),
    ("<0.1%, >99.9%", "Not zero, not all: 0.0% and 100.0% are written "
     "only for exactly none and exactly all."),
]


def measured_terms(s: dict, min_depth: int = MIN_DEPTH,
                   fraction: float = COMPLETE_FRACTION) -> list:
    """The terms of the measured sample, those of its settings included."""
    window = s["settings"]["terminal_window"]
    return TERMS[:3] + [
        ("terminal, internal, undetermined", "The origin of an end with "
         f"a primer: its template begins at most {window} bases from the "
         "conserved terminus of the segment, or farther inside "
         "(internally primed); undetermined where the mapping does not "
         "say where it lies."),
        *TERMS[3:5],
        ("internal deletion", f"At least {s['settings']['min_deletion']} "
         "bases of the reference missing in the amplicon; only the bases "
         "present count as depth."),
        TERMS[5],
        ("complete segment", f"At least {fraction:.0%} of its positions "
         f"at a depth of {min_depth}× or more; partial: at least half; "
         "else low depth."),
        TERMS[6]]


def terms_table(s: dict) -> str:
    return terms(measured_terms(s))
