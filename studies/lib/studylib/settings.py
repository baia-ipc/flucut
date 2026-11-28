"""The settings of an evaluation run: a YAML file of parameters.

An evaluation reads its parameters (arms, thresholds, seeds) from a
settings file, given to run.sh with --settings or, if not given, the
settings.yaml of the evaluation. The dataset file says what the data are;
the settings say what is measured on them.

Command line:

  python -m studylib.settings get <settings.yaml> <key>[.<key>...]
      [--default VALUE]
  python -m studylib.settings list <settings.yaml> <key> --fields a,b

`get` prints a value (a list: its items separated by spaces). `list`
prints a list of mappings, one per line, the fields tab-separated (a list
field: its items separated by spaces; a missing field: empty).
"""

import argparse
import sys

import yaml


class SettingsError(Exception):
  """a settings file without what is asked of it"""


def load(path):
  with open(path) as f:
    return yaml.safe_load(f) or {}


def lookup(settings, key):
  value = settings
  for part in key.split("."):
    if not isinstance(value, dict) or part not in value:
      raise SettingsError(f"no '{key}'")
    value = value[part]
  return value


def text(value):
  if value is None:
    return ""
  if isinstance(value, list):
    return " ".join(text(v) for v in value)
  if isinstance(value, bool):
    return "true" if value else "false"
  return str(value)


def main(argv=None):
  parser = argparse.ArgumentParser(prog="python -m studylib.settings")
  sub = parser.add_subparsers(dest="command", required=True)
  p = sub.add_parser("get")
  p.add_argument("settings")
  p.add_argument("key")
  p.add_argument("--default")
  p = sub.add_parser("list")
  p.add_argument("settings")
  p.add_argument("key")
  p.add_argument("--fields", required=True)
  args = parser.parse_args(argv)
  try:
    settings = load(args.settings)
    if args.command == "get":
      try:
        print(text(lookup(settings, args.key)))
      except SettingsError:
        if args.default is None:
          raise
        print(args.default)
    else:
      items = lookup(settings, args.key)
      if not isinstance(items, list):
        raise SettingsError(f"'{args.key}' is not a list")
      fields = args.fields.split(",")
      for item in items:
        print("\t".join(text(item.get(f)) for f in fields))
  except (SettingsError, OSError, yaml.YAMLError) as e:
    print(f"settings {args.settings}: {e}", file=sys.stderr)
    return 1
  return 0


if __name__ == "__main__":
  sys.exit(main())
