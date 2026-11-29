"""Logging set-up shared by the command-line scripts."""

import sys

from loguru import logger


def set_logger(verbose: bool, quiet: bool) -> None:
  logger.remove()
  if quiet:
    logger.add(lambda msg: None, level="DEBUG")
  elif verbose:
    logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
  else:
    logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")
