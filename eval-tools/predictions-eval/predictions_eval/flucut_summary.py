"""What flucut reports for a sample in its JSON summary
(flucut_summary.json): the section of the sample, and the coverage by
read origin which flucut estimates without mapping.

The coverage of a reference is given at up to 200 positions, as the
depth of each class of reads; these are what flucut predicts, as the
reader of its report sees it.
"""

import json

import numpy as np

from .flucut_names import (COVERAGE_CLASSES, SEGMENT_INTERNAL_SHARES,
                           STORED_NAMES, present_name)

# what the summary says about the sample and its reads, shown next to
# the values measured
SAMPLE_MEMBERS = ("reads", "ends", "short_complete", "written_by_category",
                  "sample", "read_lengths", "read_quality", "sequencing")


def load_group(path: str, group: str | None, name: str) -> dict:
    """The section of a sample in a JSON summary of flucut: the group
    named, or the one whose name the sample name contains, or all reads
    if the run had one group. The depth and the share of the positions
    which make a segment complete are added to it (`min_depth`,
    `complete_fraction`)."""
    with open(path) as handle:
        data = json.load(handle)
    section = _find_group(data, group, name, path)
    for key in ("min_depth", "complete_fraction"):
        if key in data:
            section[key] = data[key]
    _present_names(section)
    return section


def _present_names(section: dict) -> None:
    """Give the counts by category and the shares of each segment their
    present names (flucut_names.STORED_NAMES), and each segment the share
    `internal` the mapping is compared with: internally primed at either
    end."""
    present_category_counts(section)
    for segment in (section.get("sample") or {}).get("segments", []):
        for key in [k for k in segment if k in STORED_NAMES]:
            segment[present_name(key)] = segment.pop(key)
        shares = [segment[k] for k in SEGMENT_INTERNAL_SHARES
                  if segment.get(k) is not None]
        segment["internal"] = sum(shares) if shares else None


def present_category_counts(section: dict) -> None:
    """Give the counts by category of a section of a summary of flucut
    (`written_by_category`, `filtered_by_category`) their present names."""
    for key in ("written_by_category", "filtered_by_category"):
        if section.get(key):
            section[key] = present_counts(section[key])


def present_counts(counts: dict) -> dict:
    """Counts by category or class with their present names."""
    out: dict = {}
    for name, n in counts.items():
        out[present_name(name)] = out.get(present_name(name), 0) + n
    return out


def _find_group(data: dict, group: str | None, name: str, path: str) -> dict:
    groups = [g for g in data.get("groups", []) if g.get("processed")]
    for g in groups:
        if g["name"] == (group or name):
            return g
    if group is None:
        matching = [g for g in groups if g["name"] in name
                    or name in g["name"]]
        if len(matching) == 1:
            return matching[0]
        if len(groups) <= 1:
            return data.get("all")
    raise ValueError(f"group {group or name!r} not found in {path}; "
                     f"groups: {', '.join(g['name'] for g in groups)}")


def sample_members(section: dict) -> dict:
    """The members of a section which describe the sample (None for
    those the summary does not have)."""
    out = {key: section.get(key) for key in SAMPLE_MEMBERS}
    out["min_depth"] = section.get("min_depth", 50)
    out["complete_fraction"] = section.get("complete_fraction", 0.9)
    return out


def read_coverage(section: dict) -> dict[str, dict[str, np.ndarray]]:
    """The coverage of a section: for each reference name, the positions
    given (0-based, key "positions") and the depth of each class at
    them."""
    out = {}
    for entry in section.get("coverage") or []:
        positions = np.array(entry["positions"], dtype=float)
        if len(positions) < 2:
            continue
        profiles = {COVERAGE_CLASSES[present_name(key)]:
                    np.array(depth, dtype=float)
                    for key, depth in entry["depth"].items()
                    if present_name(key) in COVERAGE_CLASSES}
        profiles["positions"] = positions
        out[entry["reference"]] = profiles
    return out


def on_references(coverage: dict[str, dict[str, np.ndarray]],
                  references: list, lift: dict
                  ) -> dict[str, dict[str, list[float]]]:
    """The profiles of read_coverage() at each position of the chosen
    references: a profile given on another reference of the same segment
    is transferred by the position map `lift` (see
    amplicon_classifier.references.position_maps()), and interpolated
    between the positions given. The profiles of several references of
    flucut which land on one chosen reference are added (flucut can
    locate the reads of a segment in more than one of its references); a
    reference without depth tells nothing and is left out."""
    lengths = {r.name: r.length for r in references}
    sums: dict[str, dict[str, np.ndarray]] = {}
    for name, profiles in coverage.items():
        categories = [c for c in profiles if c != "positions"]
        if not categories:
            continue
        positions = profiles["positions"]
        if name in lift:
            name, mapped = lift[name]
            positions = mapped[np.minimum(positions.astype(int),
                                          len(mapped) - 1)]
        if name not in lengths:
            continue
        positions = np.maximum.accumulate(positions.astype(float))
        positions += np.arange(len(positions)) * 1e-6
        at = np.arange(lengths[name])
        on_reference = sums.setdefault(name, {})
        for category in categories:
            depth = np.interp(at, positions, profiles[category], left=0,
                              right=0)
            on_reference[category] = on_reference.get(category, 0) + depth
    return {name: {category: depth.round(1).tolist()
                   for category, depth in profiles.items()}
            for name, profiles in sums.items()}
