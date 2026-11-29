"""The fixtures of the tests (helpers: testing.py)."""

import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."),
                os.path.join(HERE, "..", "..", "amplicon-classifier"),
                os.path.join(HERE, "..", "..", "predictions-eval"),
                os.path.join(HERE, "..", "..", "amplicon-classifier", "tests")]

from testing import make_params, make_reference  # noqa: E402


@pytest.fixture
def params():
    return make_params()


@pytest.fixture
def reference():
    return make_reference()
