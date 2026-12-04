"""The HTML report of a sample: what the mapping shows about the reads
and the segments, then the tables with every number, shown on request.

The cards are functions of the summary, so that the reports of the
comparison packages show the same ones next to what they compare."""

from html import escape

from .html import (badge, card, chip, chips, key_values, more,
                   note, num, page, pct, section, stacked_bar, table, tile,
                   tiles, write_page)
from .origins import MEASURED_ORIGIN, ORIGINS, origin_counts
from .report_details import measured_details, terms_table
from .report_segments import (COMPLETE_FRACTION, MIN_DEPTH, measured_stats,
                              segments_card)
from .report_subtype import subtype_card

READ_CLASSES = [
    ("influenza", "influenza", "c-full"),
    ("offtarget", "other amplicons", "c-p1"),
    ("one_primer", "not mapped, one primer", "c-short"),
    ("no_primer", "not mapped, no primer", "c-oth"),
    ("dimer", "primer dimers", "c-nw")]
FLAG_INTERNAL, FLAG_DELETION, FLAG_OFFTARGET = 0.1, 0.5, 0.05
SITES_SHOWN = 5
ORIGIN_ORDER = ORIGINS[1:] + ORIGINS[:1]


def head(s: dict, title: str, program: str, rows: list[list],
         what: str) -> str:
    """The title of a report, with its inputs and settings folded."""
    settings = s["settings"]
    primers = ", ".join(f"{p['name']} ({p['sequence']})"
                        for p in settings["primers"])
    rows = rows + [
        ["primers", primers],
        ["classification", f"primer errors up to "
         f"{settings['error_rate']:.0%} of the primer; terminal: "
         f"at most {settings['terminal_window']} bases from the "
         f"conserved terminus; deletion: at least "
         f"{settings['min_deletion']} bases"]]
    return (f"<h1><small>{escape(title)}</small>{escape(s['sample'])}</h1>"
            f'<p class="sub">{escape(what)} · {escape(program)} · '
            f"{escape(s['updated'])}</p>"
            + more("Inputs and settings",
                   table(["", ""], rows, cls="params")))


def _head(s: dict) -> str:
    inputs = s["inputs"]
    return head(s, "amplicon classifier",
                f"amplicon-classifier {s['version']}",
                [["reads", ", ".join(inputs["reads"])],
                 ["references", inputs["references"]]],
                "Measured from the base-by-base mapping of every read")


def flags(s: dict, min_depth: int = MIN_DEPTH,
          fraction: float = COMPLETE_FRACTION) -> str:
    """The state of the segments as measured, and what deserves
    attention."""
    stats = [measured_stats(s, ref, min_depth, fraction)
             for ref in s["references"]]
    found = [x for x in stats if x["state"] != "missing"]
    complete = sum(x["state"] == "complete" for x in found)
    out = [badge("ok" if found and complete == len(stats) else "warn",
                 f"{complete}/{len(stats)} segments complete")]
    reads, classes = s["reads"]["total"], s["reads"]["classes"]
    if reads and classes.get("offtarget", 0) >= FLAG_OFFTARGET * reads:
        out.append(chip(f"{pct(classes['offtarget'], reads, 0)} of reads "
                        f"are amplicons of another template"))
    for key, limit, what in (
            ("internal", FLAG_INTERNAL, "of depth internally primed"),
            ("deletion", FLAG_DELETION,
             "of depth from reads with an internal deletion")):
        named = [f"{ref['gene']} {x[key]:.0%}"
                 for ref, x in zip(s["references"], stats)
                 if x["state"] != "missing" and (x[key] or 0) >= limit]
        if named:
            out.append(chip(f"{', '.join(named)} {what}"))
    return chips(*out) + note(
        f"Complete: at least {fraction:.0%} of the positions at a depth "
        f"of {min_depth}× or more, measured.")


def tiles_card(s: dict, read_note: str = "") -> str:
    """The main numbers; `read_note`: about the reads, after their
    bases."""
    reads, classes = s["reads"]["total"], s["reads"]["classes"]
    amplicons = s["amplicons"]
    total = amplicons["total"]
    complete = sum(c["amplicons"] for c in s["complete_amplicons"])
    left = s["ends"].get("left", {})
    primed = sum(sum(v.values()) for k, v in left.items() if k != "none")
    internal = sum(v.get("internal", 0) for k, v in left.items()
                   if k != "none")
    deletion = amplicons["categories"].get("deletion", 0)
    out = [tile(num(reads), "reads",
                f"{s['reads']['bases'] / 1e6:,.1f} Mb{read_note}")]
    subtype = s.get("subtype")
    if subtype:
        genes = subtype["genes"]
        out.append(tile(subtype["measured"] or "–", "subtype, mapping",
                        f"HA {genes['HA']['reads']:,}, NA "
                        f"{genes['NA']['reads']:,} of the first "
                        f"{subtype['sampled_reads']:,} reads"))
    out += [
        tile(pct(classes.get("influenza", 0), reads), "map to influenza",
             f"{classes.get('influenza', 0):,} of {reads:,} reads"),
        tile(num(total), "influenza amplicons", "a read can hold several"),
        tile(pct(complete, total), "with both primers",
             f"{complete:,} of {total:,} amplicons"),
        tile(pct(internal, primed), "5′ ends internally primed",
             f"{internal:,} of {primed:,} 5′ ends with a primer"),
        tile(pct(deletion, total), "with an internal deletion",
             f"{deletion:,} of {total:,} amplicons")]
    return tiles(*out)


def read_classes_bar(s: dict) -> str:
    classes = s["reads"]["classes"]
    return stacked_bar("What the reads are", "reads",
                       [(cls, label, classes.get(key, 0))
                        for key, label, cls in READ_CLASSES])


def origins_bar(s: dict) -> str:
    counts = origin_counts(s["amplicons"]["categories"], MEASURED_ORIGIN)
    return stacked_bar(
        "Amplicons by origin, measured", "influenza amplicons",
        [(f"c-{key}", label, counts[key]) for key, label in ORIGIN_ORDER])


def primers_bar(s: dict) -> str:
    classes, primers = s["reads"]["classes"], s["amplicons"]["primers"]
    off = classes.get("offtarget", 0) + classes.get("dimer", 0)
    return stacked_bar(
        "Primers found, measured", "amplicons and reads not mapped",
        [("c-full", "both", primers.get("2", 0) + off),
         ("c-p1", "one", primers.get("1", 0) + classes.get("one_primer", 0)),
         ("c-oth", "none", primers.get("0", 0)
          + classes.get("no_primer", 0))])


def read_numbers(s: dict) -> str:
    """Reads with several amplicons, joined to another template, on the
    minus strand, and the junctions between amplicons."""
    reads, amplicons = s["reads"], s["amplicons"]
    per_read = reads["amplicons_per_read"]
    mapped = sum(per_read.values())
    several = sum(v for k, v in per_read.items() if k != "1")
    minus = amplicons.get("strand", {}).get("-", 0)
    items = [("several amplicons in the read", num(several),
              pct(several, mapped)),
             ("joined to another template",
              num(reads["joined_not_influenza"]),
              pct(reads["joined_not_influenza"], mapped)),
             ("amplicons on the minus strand", num(minus),
              pct(minus, amplicons["total"]))]
    items += [(kind, num(n), "") for kind, n in
              sorted(reads["junctions"].items())]
    return key_values(items) + note(
        "Shares in the list: of the reads which map, of the amplicons. "
        "The last lines count the junctions between the amplicons of a "
        "read.")


def _reads_card(s: dict) -> str:
    return card("Reads", read_classes_bar(s), origins_bar(s),
                primers_bar(s), read_numbers(s))


def sites_card(s: dict, extra: tuple[str, callable] | None = None
               ) -> str:
    """The largest internal priming sites; `extra`: a column added by a
    comparison, its title and its value for a site."""
    sites = s["internal_sites"]
    if not sites:
        return card("Internal priming sites",
                    note("No internally primed end was found."))
    total = s["amplicons"]["total"]

    def line(site: dict) -> list:
        row = [site["gene"], site["side"], site["position"], site["reads"],
               pct(site["reads"], total)]
        return row + [extra[1](site)] if extra else row

    headers = ["segment", "end", "position", "reads", "% of amplicons"] \
        + ([extra[0]] if extra else [])
    parts = [table(headers, [line(x) for x in sites[:SITES_SHOWN]])]
    if len(sites) > SITES_SHOWN:
        parts.append(more(
            f"{min(len(sites), 40) - SITES_SHOWN} smaller sites, of "
            f"{s['internal_sites_total']:,}",
            table(headers, [line(x) for x in sites[SITES_SHOWN:40]])))
    parts.append(note("Position: first base after the primer (left end), "
                      "last base before it (right end)."))
    return card("Internal priming sites", *parts)


def write_report(s: dict, path: str) -> None:
    """Write the HTML report of the summary `s`."""
    body = [_head(s),
            section("sample", "The sample, measured",
                    flags(s), tiles_card(s), subtype_card(s),
                    f'<div class="cols">{_reads_card(s)}<div>'
                    f'{sites_card(s)}</div></div>',
                    segments_card(s)),
            section("details", "All numbers", measured_details(s),
                    open_=False),
            terms_table(s)]
    write_page(path, page(f"amplicon classifier: {s['sample']}", *body))
