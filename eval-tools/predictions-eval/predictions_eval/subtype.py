"""The subtype flucut assigned against the one the mapping shows (see
amplicon_classifier.subtype) and the ones IRMA assembled: whether they
are the same. flucut is judged on HA and NA only; the references of the
other segments are compared as information."""

from amplicon_classifier.subtype import PARTS, join, part

STATUS = {"same": "ok", "different": "bad", "unknown": "na"}


def _compare(measured: str | None, said: str | None) -> str:
    if measured is None or said is None:
        return "unknown"
    return "same" if measured == said else "different"


def _verdict(genes: dict, flucut: str | None, measured: dict) -> tuple[str,
                                                                       str]:
    """Whether the subtype of flucut is the one the mapping shows, and
    a line which says it."""
    states = [genes[gene]["status"] for gene in PARTS]
    if "different" in states:
        return "different", f"Subtype: flucut {flucut}, mapping " \
                            f"{measured['measured']}"
    if states == ["same", "same"]:
        return "same", f"Subtype {flucut}: confirmed by the mapping"
    if flucut is None:
        why = "flucut assigned none"
    else:
        why = ", ".join(
            f"{gene} {measured['genes'][gene]['reads']} mapped reads" if
            measured["genes"][gene]["type"] is None
            else f"flucut gives no {letter}"
            for gene, letter in PARTS.items()
            if genes[gene]["status"] == "unknown")
    return "unknown", f"Subtype: cannot be told ({why})"


def subtype_comparison(measured: dict, flucut_sample: dict | None,
                       irma: dict[str, str | None]) -> dict:
    """The subtype of flucut against the mapping. `measured`: the member
    `subtype` of the classifier's summary; `flucut_sample`: the member
    `sample` of the summary of flucut; `irma`: the subtype of each IRMA
    run, by label (from the summary of irma-before-after)."""
    flucut = (flucut_sample or {}).get("subtype")
    genes = {}
    for gene, letter in PARTS.items():
        said = part(flucut, letter)
        genes[gene] = {"flucut": said,
                       "status": _compare(measured["genes"][gene]["type"],
                                          said)}
    status, text = _verdict(genes, flucut, measured)
    said_segments = {seg["segment"]: seg for seg in
                     (flucut_sample or {}).get("segments", [])}
    subtypes = measured.get("reference_subtypes", {})
    segments = []
    for row in measured["segments"]:
        reference = (said_segments.get(row.get("segment")) or {}) \
            .get("reference")
        segments.append({
            "gene": row["gene"], "flucut_reference": reference,
            "flucut_reference_subtype": subtypes.get(reference),
            "same_reference": reference == row["reference"]
            if reference else None})
    return {"status": status, "text": text, "flucut": flucut,
            "mapping": join(measured["genes"]["HA"]["type"],
                            measured["genes"]["NA"]["type"]),
            "irma": irma, "genes": genes, "segments": segments}
