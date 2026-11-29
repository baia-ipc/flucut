"""The segments of a sample, one strip for each: the numbers measured,
the coverage by read origin, and the lengths of the complete amplicons.

The comparison packages draw the same strip with what they add to it
(`Compared`): a second column of numbers and a second coverage plot (the
predictions of flucut), depth lines (IRMA), notes, a mark.
"""

from dataclasses import dataclass, field
from html import escape

from .html import Markup, badge, card, legend, note, num, pct
from .origins import (MEASURED_ORIGIN, ORIGINS, STATE_LABELS, STATE_STATUS,
                      by_origin, depth_stats, low_intervals)
from .plots import coverage_plot, length_plot

LINE_CLASSES = ["c-line", "c-dash", "c-dash"]
MIN_DEPTH, COMPLETE_FRACTION = 50, 0.9


@dataclass
class Compared:
    """What a comparison adds to the strip of a segment."""
    label: str = ""                     # column of the numbers ("flucut")
    stats: dict | None = None           # origins.depth_stats() of it
    profiles: dict | None = None        # its depth by category ...
    classes: dict | None = None         # ... and the origin of each
    complete: dict | None = None        # its complete amplicons
    lines: dict = field(default_factory=dict)   # depth lines, by label
    notes: str = ""                     # HTML below the numbers
    mark: str = ""                      # badge next to the name
    min_depth: int = MIN_DEPTH
    complete_fraction: float = COMPLETE_FRACTION


def largest_sites(s: dict) -> dict[str, int]:
    """The position of the largest internal priming site of each
    reference."""
    largest = {}
    for site in s["internal_sites"]:
        largest.setdefault(site["reference"], site["position"])
    return largest


def measured_stats(s: dict, ref: dict, min_depth: int = MIN_DEPTH,
                   fraction: float = COMPLETE_FRACTION) -> dict:
    """What the measured depth says about a segment."""
    return depth_stats(s["coverage"][ref["name"]]["measured"],
                       MEASURED_ORIGIN, min_depth, fraction)


def _state(stats: dict | None) -> Markup | None:
    if stats is None:
        return None
    return Markup(badge(STATE_STATUS[stats["state"]],
                        STATE_LABELS[stats["state"]]))


def _share(stats: dict | None, key: str) -> str | None:
    if stats is None or stats.get(key) is None:
        return None
    return pct(stats[key], 1)


def _depth(stats: dict | None) -> str | None:
    if stats is None or stats.get("median_depth") is None:
        return None
    return f"{stats['median_depth']:,.0f}×"


def _numbers(measured: dict, complete: dict, c: Compared) -> str:
    """The numbers of a segment: measured and, if given, compared."""
    other, said = c.stats, c.complete or {}
    both = other is not None or bool(said)
    lines = [
        ("state", _state(measured), _state(other)),
        ("median depth", _depth(measured), _depth(other)),
        (f"at ≥{c.min_depth}×", _share(measured, "well_covered"),
         _share(other, "well_covered")),
        ("covered", _share(measured, "covered"), _share(other, "covered")),
        ("share of the depth",),
        ("internally primed", _share(measured, "internal"),
         _share(other, "internal")),
        ("internal deletion", _share(measured, "deletion"),
         _share(other, "deletion")),
        ("minus strand", _share(measured, "minus_strand"),
         _share(other, "minus_strand")),
        ("complete amplicons",),
        ("number", num(complete["amplicons"]),
         num(said["amplicons"]) if said else None),
        ("short", pct(complete["short"], complete["amplicons"]),
         pct(said["short"], said["amplicons"]) if said else None)]
    out = ['<table><tr><th class="l"></th><th>measured</th>'
           + (f"<th>{escape(c.label)}</th>" if both else "") + "</tr>"]
    for line in lines:
        if len(line) == 1:
            out.append(f'<tr><td class="kh" colspan="{3 if both else 2}">'
                       f"{line[0]}</td></tr>")
            continue
        cells = "".join(f"<td>{value if value is not None else '–'}</td>"
                        for value in line[1:(3 if both else 2)])
        out.append(f'<tr><td class="l">{escape(line[0])}</td>{cells}</tr>')
    return "".join(out) + "</table>"


def _coverage(s: dict, ref: dict, c: Compared) -> str | None:
    """The coverage measured and, below it and on the same scale, the
    one compared (None: nothing maps to the reference)."""
    cover = s["coverage"][ref["name"]]
    measured = by_origin(cover["measured"], MEASURED_ORIGIN)
    ymax = float(sum(measured.values()).max())
    other = None
    if c.profiles:
        other = by_origin(c.profiles, c.classes)
        ymax = max(ymax, float(sum(other.values()).max()))
    if ymax == 0:
        return None
    for depth in c.lines.values():
        ymax = max(ymax, max(depth))
    out = coverage_plot(measured, ref["length"], ymax, c.min_depth,
                        low_intervals(cover["measured"], c.min_depth),
                        c.lines, largest_sites(s).get(ref["name"]))
    if other is None:
        return out
    return ('<p class="note">measured (mapping)</p>' + out
            + f'<p class="note">predicted ({escape(c.label)})</p>'
            + coverage_plot(other, ref["length"], ymax, c.min_depth,
                            low_intervals(c.profiles, c.min_depth)))


def _lengths(s: dict, complete: dict, c: Compared) -> str:
    said = c.complete or {}
    settings = s.get("settings", {})
    text = (f"{num(complete['amplicons'])} complete amplicons, "
            f"{pct(complete['short'], complete['amplicons'])} short")
    if said:
        text += (f" · {c.label} {num(said['amplicons'])}, "
                 f"{pct(said['short'], said['amplicons'])} short")
    if not complete["amplicons"] and not said.get("amplicons"):
        return note("no complete amplicons")
    return length_plot(complete["histogram"], said.get("histogram"),
                       settings.get("length_bin", 10),
                       complete["reference_length"],
                       settings.get("short_fraction", 0.9)) + note(text)


def segment_strip(s: dict, ref: dict, compared: Compared | None = None,
                  title: str | None = None) -> str | None:
    """The strip of a reference (None: nothing maps to it); `title`:
    shown instead of the name of the segment."""
    c = compared or Compared()
    coverage = _coverage(s, ref, c)
    if coverage is None:
        return None
    complete = next(x for x in s["complete_amplicons"]
                    if x["reference"] == ref["name"])
    measured = measured_stats(s, ref, c.min_depth, c.complete_fraction)
    state = measured["state"]
    mark = c.mark or badge(STATE_STATUS[state], STATE_LABELS[state])
    identity = f" · identity {pct(ref['identity'], 1, 2)}" \
        if ref.get("identity") else ""
    return (
        f'<div class="seg" id="seg-{escape(ref["gene"])}">'
        f'<div class="sinfo"><div class="sname">'
        f'<b>{escape(title or ref["gene"])}</b>{mark}</div>'
        + note(f"{ref['name']} · {ref['length']:,} b{identity}")
        + _numbers(measured, complete, c) + c.notes
        + f'</div><div class="scov">{coverage}</div>'
        f'<div class="slen">{_lengths(s, complete, c)}</div></div>')


def strips_head(min_depth: int, compared_label: str = "",
                lines: list[str] = ()) -> str:
    """The titles and the legends above the strips."""
    cover = [(f"c-{key}", label) for key, label in ORIGINS[1:] + ORIGINS[:1]]
    cover.append(("c-low", f"below {min_depth}×"))
    cover.append(("c-site", "largest internal priming site"))
    cover += [(LINE_CLASSES[k % 3], f"depth of {label}")
              for k, label in enumerate(lines)]
    lengths = [("c-full", "full length"), ("c-short", "short")]
    if compared_label:
        lengths.append(("c-line", compared_label))
    return ('<div class="seghead"><span></span><div>'
            f"<b>Coverage by read origin</b>{legend(cover)}</div><div>"
            f"<b>Complete amplicons by length (bases)</b>{legend(lengths)}"
            "</div></div>")


def segments_card(s: dict, compared: dict[str, Compared] | None = None,
                  compared_label: str = "", lines: list[str] = (),
                  min_depth: int = MIN_DEPTH) -> str:
    """The strips of all segments of a sample; `compared`: what a
    comparison adds to each, by reference name."""
    strips, missing = [], []
    for ref in s["references"]:
        strip = segment_strip(s, ref, (compared or {}).get(ref["name"]))
        if strip:
            strips.append(strip)
        else:
            missing.append(ref["gene"])
    parts = [strips_head(min_depth, compared_label, lines), *strips]
    if missing:
        parts.append(note("No reads map to: " + ", ".join(missing) + "."))
    return card("Segments", *parts)
