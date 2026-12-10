"""Every name of flucut's output which the evaluation reads: the values
of the `ct` tag, the classes of the coverage in flucut_summary.json, the
read categories it counts, and the cover classes into which its reads are
drawn here.

This is the only place where these names are written; flucut can rename
or add a class, and only this module follows it. The mapping
(amplicon-classifier) uses flucut's names for its categories
(amplicon_classifier.amplicons.CATEGORIES) and cover classes
(amplicon_classifier.origins.COVER_CLASSES), so that the two are
compared name by name.

Outputs written with other spellings of a name are translated by
STORED_NAMES; the readers of this package (flucut_tags, flucut_summary)
pass every name through it, so that outputs of either spelling are read
side by side.
"""

# values of the tag `ct`: the category flucut gave a read
CT_TERMINAL_5P = "terminal_5p"  # primed at a terminus, 5' end
CT_INTERNAL_5P = "internal_5p"  # primed inside the segment at the 5' end
CT_INTERNAL_3P = "internal_3p"  # at the 3' end, the 5' end not internal
CT_DELETION = "deletion"
CT_FRAGMENT = "fragment"
# placed on no segment: a complete amplicon, any other read
CT_UNPLACED = ("unplaced_amplicon", "unplaced_fragment")
CT_VALUES = (CT_TERMINAL_5P, CT_INTERNAL_5P, CT_INTERNAL_3P, CT_DELETION,
             CT_FRAGMENT, *CT_UNPLACED)

# other spellings of the names of the categories, of the coverage classes
# and of the shares of a segment, with the present name of each
STORED_NAMES = {"full": CT_TERMINAL_5P,
                "median_full_depth": "median_terminal_5p_depth",
                "internal": CT_INTERNAL_5P,
                "unplaced": "unplaced_amplicon",
                "unknown": "unplaced_fragment",
                "internal_plus": "internal_5p_plus",
                "internal_minus": "internal_5p_minus"}


def present_name(name: str) -> str:
    """The present name of a category or class, whichever spelling an
    output of flucut has."""
    return STORED_NAMES.get(name, name)


# values of the tags `ol`, `or` and `of`: the origin flucut gives an end
OL_TERMINAL = "terminal"
OL_INTERNAL = "internal"
OL_UNKNOWN = "unknown"
# the calls of an end by flucut: the origin of its primer (its `unknown`
# is `not_located`: a primer whose site it cannot tell), or no primer
CALLS = ["terminal", "internal", "not_located", "no primer"]
# the calls of an end by the mapping, which has no not-located ends
MAPPING_CALLS = ["terminal", "internal", "no primer"]
# the call of an end the mapping cannot classify: excluded from the scores
UNDETERMINED = "undetermined"
CALL_OF_ORIGIN = {OL_TERMINAL: "terminal", OL_INTERNAL: "internal",
                  OL_UNKNOWN: "not_located"}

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
CT_CATEGORIES = {CT_TERMINAL_5P: "terminal", CT_INTERNAL_5P: "internal_5p",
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


# the cover classes and the categories by origin (see
# amplicon_classifier.origins.ORIGINS)
PREDICTED_ORIGIN = {CT_TERMINAL_5P: "full", CT_INTERNAL_5P: "int",
                    CT_INTERNAL_3P: "int", CT_DELETION: "del",
                    CT_FRAGMENT: "oth", CT_UNPLACED[0]: "oth",
                    CT_UNPLACED[1]: "oth", "terminal+": "full",
                    "terminal-": "full",
                    "internal_5p+": "int", "internal_5p-": "int",
                    "internal_3p+": "int", "internal_3p-": "int",
                    "deletion": "del", "no_primer": "oth",
                    "not_located": "oth"}
# the categories of `written_by_category` in flucut_summary.json, by
# origin: the fragments and the reads placed on no segment are "other"
WRITTEN_BY_ORIGIN = {"full": (CT_TERMINAL_5P,),
                     "int": (CT_INTERNAL_5P, CT_INTERNAL_3P),
                     "del": (CT_DELETION,),
                     "oth": (CT_FRAGMENT, *CT_UNPLACED)}

# the counts of the ends in flucut_summary.json (member `ends`), by the
# side of the end and the terminus of its primer
SUMMARY_ENDS = {("left", "12"): "left", ("right", "13"): "right",
                ("right", "12"): "right_left_primer"}
# the category of a read from its cover class, for outputs of flucut
# without the tag `ct`
CT_OF_COVER = {"terminal+": CT_TERMINAL_5P, "terminal-": CT_TERMINAL_5P,
               "internal_5p+": CT_INTERNAL_5P,
               "internal_5p-": CT_INTERNAL_5P,
               "internal_3p+": CT_INTERNAL_3P,
               "internal_3p-": CT_INTERNAL_3P, "no_primer": CT_FRAGMENT,
               "not_located": CT_UNPLACED[1], "deletion": CT_DELETION}

# in the report
FLUCUT_LABELS = {
    "terminal+": "5′ terminal, plus strand",
    "terminal-": "5′ terminal, minus strand",
    "internal_5p+": "internally primed at the 5′ end, plus strand",
    "internal_5p-": "internally primed at the 5′ end, minus strand",
    "internal_3p+": "internally primed at the 3′ end, plus strand",
    "internal_3p-": "internally primed at the 3′ end, minus strand",
    "no_primer": "other: no primer at the 5′ end",
    "deletion": "internal deletion", "not_located": "other: not located"}
