"""The dataset file is read like the evaluations of code/studies read it."""

import importlib.util
import os

from sample_runner import dataset

HERE = os.path.dirname(os.path.abspath(__file__))
STUDYLIB = os.path.join(HERE, "..", "..", "..", "studies", "lib",
                        "studylib", "dataset.py")


def studylib_dataset():
    spec = importlib.util.spec_from_file_location("studylib_dataset",
                                                  STUDYLIB)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_same_columns_are_paths_as_in_studylib():
    study = studylib_dataset()
    assert dataset.PATH_COLUMNS == study.PATH_COLUMNS
    for name in ("reads_1", "truth", "x_dir", "y_path", "sample", "note"):
        assert dataset.is_path_column(name) == study.is_path_column(name)
