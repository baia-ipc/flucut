"""The labels of the IRMA runs compared."""

from irma_before_after.compare import _labels


def test_labels_from_the_directory_names():
    assert _labels(["out/s1_IRMA", "out/s1_flucut_IRMA"], "s1") == \
        ["IRMA", "flucut_IRMA"]


def test_labels_where_the_paths_differ():
    # runs in directories of the same name: the directory, from the
    # top, in which their paths differ
    assert _labels(["/d/IRMA/raw/set/run/barcode08",
                    "/d/IRMA/flucut-default/set/run/barcode08"],
                   "run_barcode08") == ["raw", "flucut-default"]
