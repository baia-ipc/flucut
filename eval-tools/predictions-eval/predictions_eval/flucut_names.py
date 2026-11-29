"""Every name of flucut's output which the evaluation reads: the values
of the `ct` tag, the classes of the coverage in flucut_summary.json, the
read categories it counts, and the cover classes into which its reads are
drawn here.

This is the only place where these names are written; flucut can rename
or add a class, and only this module follows it. The classes of the
mapping (amplicon_classifier.amplicons.CATEGORIES) are the classifier's
own and are not flucut's names, although some read alike.

Outputs of flucut written before its categories were renamed carry the
names of STORED_NAMES; the readers of this package (flucut_tags,
flucut_summary) translate them through it, so that results of both
spellings can be read side by side.
"""

# values of the tag `ct`: the category flucut gave a read
CT_FULL = "full"
CT_INTERNAL_5P = "internal_5p"  # primed inside the segment at the 5' end
CT_INTERNAL_3P = "internal_3p"  # at the 3' end, the 5' end not internal
CT_DELETION = "deletion"
CT_FRAGMENT = "fragment"
# placed on no segment: a complete amplicon, any other read
CT_UNPLACED = ("unplaced_amplicon", "unplaced_fragment")
CT_VALUES = (CT_FULL, CT_INTERNAL_5P, CT_INTERNAL_3P, CT_DELETION,
             CT_FRAGMENT, *CT_UNPLACED)

# the names of the categories, of the coverage classes and of the shares
# of a segment in outputs written before flucut renamed them, and the
# present name of each
STORED_NAMES = {"internal": CT_INTERNAL_5P,
                "unplaced": "unplaced_amplicon",
                "unknown": "unplaced_fragment",
                "internal_plus": "internal_5p_plus",
                "internal_minus": "internal_5p_minus"}


def present_name(name: str) -> str:
    """The present name of a category or class, whichever spelling an
    output of flucut has."""
    return STORED_NAMES.get(name, name)


# values of the tags `ol`, `or` and `of`: the origin flucut gives an end.
# They are the words of the origins of the mapping too (terminal,
# internal), which the tables of agreement.py and report_compare.py cross.
OL_TERMINAL = "terminal"
OL_INTERNAL = "internal"
OL_UNKNOWN = "unknown"

# the cover classes: the bands into which flucut's reads are drawn here,
# with the strand where flucut gives one
FLUCUT_CATEGORIES = ["terminal+", "terminal-", "internal_5p+", "internal_5p-",
                     "internal_3p+", "internal_3p-", "no_primer",
                     "not_located", "deletion"]
NOT_LOCATED = "not_located"
NO_PRIMER = "no_primer"
DELETION = "deletion"
# the kind (cover class without strand) of the values of `ct` which name
# a stranded cover class, and of a 5' end by its origin
CT_CATEGORIES = {CT_FULL: "terminal", CT_INTERNAL_5P: "internal_5p",
                 CT_INTERNAL_3P: "internal_3p"}
KIND_OF_ORIGIN = {OL_TERMINAL: "terminal", OL_INTERNAL: "internal_5p"}
# the classes of the coverage in flucut_summary.json, as cover classes
COVERAGE_CLASSES = {"terminal_plus": "terminal+",
                    "terminal_minus": "terminal-",
                    "internal_5p_plus": "internal_5p+",
                    "internal_5p_minus": "internal_5p-",
                    "internal_3p_plus": "internal_3p+",
                    "internal_3p_minus": "internal_3p-",
                    "no_primer": "no_primer", "not_located": "not_located",
                    "deletion": "deletion"}
STRANDED = ("terminal+", "terminal-", "internal_5p+", "internal_5p-",
            "internal_3p+", "internal_3p-")
MINUS = ("terminal-", "internal_5p-", "internal_3p-")
# the shares of the depth of a segment in flucut_summary.json
# (sample.segments[]) which are internally primed, at either end
SEGMENT_INTERNAL_SHARES = ("internal_5p", "internal_3p")


def stranded(kind: str, minus: bool) -> str:
    """The stranded cover class of a kind ("terminal", "internal_5p",
    "internal_3p")."""
    return kind + ("-" if minus else "+")


# the cover classes by origin (see amplicon_classifier.origins.ORIGINS)
PREDICTED_ORIGIN = {"terminal+": "full", "terminal-": "full",
                    "internal_5p+": "int", "internal_5p-": "int",
                    "internal_3p+": "int", "internal_3p-": "int",
                    "deletion": "del", "no_primer": "oth",
                    "not_located": "oth"}
# the categories of `written_by_category` in flucut_summary.json, by
# origin: the fragments and the reads placed on no segment are "other"
WRITTEN_BY_ORIGIN = {"full": (CT_FULL,),
                     "int": (CT_INTERNAL_5P, CT_INTERNAL_3P),
                     "del": (CT_DELETION,),
                     "oth": (CT_FRAGMENT, *CT_UNPLACED)}

# the counts of the ends in flucut_summary.json (member `ends`), by the
# names of the ends compared here (flucut_tags.ENDS)
SUMMARY_ENDS = {"left": "left", "right": "right",
                "right_uni12": "right_left_primer"}

# in the report
FLUCUT_LABELS = {
    "terminal+": "full template, plus strand",
    "terminal-": "full template, minus strand",
    "internal_5p+": "internally primed at the 5′ end, plus strand",
    "internal_5p-": "internally primed at the 5′ end, minus strand",
    "internal_3p+": "internally primed at the 3′ end, plus strand",
    "internal_3p-": "internally primed at the 3′ end, minus strand",
    "no_primer": "other: no primer at the 5′ end",
    "deletion": "internal deletion", "not_located": "other: not located"}
