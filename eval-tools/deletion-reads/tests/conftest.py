"""The fixtures of the tests."""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(HERE, "..")
COMMAND = os.path.join(PACKAGE, "deletion-reads")
sys.path.insert(0, PACKAGE)
