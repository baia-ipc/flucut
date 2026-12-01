"""Make the package sample_runner importable (the generic code that
processes the samples, in eval-tools/sample-runner of the flucut
repository): its directory is `sample_runner` of config/config.yaml, or
the environment variable SAMPLE_RUNNER if set. Import this module before
importing from sample_runner."""

import os
import sys

import yaml

CONFIG = os.path.join(os.path.dirname(__file__), "..", "config",
                      "config.yaml")


def directory() -> str:
    if os.environ.get("SAMPLE_RUNNER"):
        return os.environ["SAMPLE_RUNNER"]
    with open(CONFIG) as handle:
        return yaml.safe_load(handle)["sample_runner"]


if directory() not in sys.path:
    sys.path.insert(0, directory())
