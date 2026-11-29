"""The configurations of configs.tsv, resolved for one kind of reads.

A configuration whose parameters are "tuned" takes those chosen by the
tuning (results/tuning/chosen.tsv, written by choose_tuned.py) for the
kind of reads; "tuned:k=v|w" restricts the choice to the parameter sets
with these values (e.g. the anchored ones).

Usage:
  configs.py list <configs.tsv> <kind>
      the configurations run on reads of this kind, one per line
  configs.py params <configs.tsv> <chosen.tsv> <config> <kind>
      the family and the parameters of a configuration, tab-separated
  configs.py tuned <configs.tsv>
      the tuned configurations: name, family, restriction
"""

import sys


def read_tsv(path):
  """The rows of a table with a header line, comments (#) skipped."""
  rows = []
  header = None
  with open(path) as f:
    for line in f:
      if line.startswith("#") or not line.strip():
        continue
      fields = line.rstrip("\n").split("\t")
      if header is None:
        header = fields
        continue
      fields += [""] * (len(header) - len(fields))
      rows.append(dict(zip(header, fields)))
  return rows


def runs_on(config, kind):
  return config["kinds"] == "all" or kind in config["kinds"].split(",")


def restriction(params):
  """The values allowed by "tuned:k=v|w ..." as {k: {v, w}}."""
  allowed = {}
  for item in params.partition(":")[2].split():
    key, _, values = item.partition("=")
    allowed[key] = set(values.split("|"))
  return allowed


def matches(param_set, allowed):
  """Whether a parameter set "k=v k=v" has the allowed values."""
  values = dict(item.split("=", 1) for item in param_set.split())
  return all(values.get(k) in v for k, v in allowed.items())


def main():
  args = sys.argv[1:]
  if len(args) == 3 and args[0] == "list":
    for c in read_tsv(args[1]):
      if runs_on(c, args[2]):
        print(c["name"])
  elif len(args) == 2 and args[0] == "tuned":
    for c in read_tsv(args[1]):
      if c["params"].startswith("tuned"):
        print("%s\t%s\t%s" % (c["name"], c["family"],
                              c["params"].partition(":")[2]))
  elif len(args) == 5 and args[0] == "params":
    configs = {c["name"]: c for c in read_tsv(args[1])}
    config, kind = configs[args[3]], args[4]
    params = config["params"]
    if params.startswith("tuned"):
      chosen = [r for r in read_tsv(args[2])
                if r["config"] == config["name"] and r["kind"] == kind]
      if len(chosen) != 1:
        sys.exit("no tuned parameters of %s for %s reads"
                 % (config["name"], kind))
      params = chosen[0]["params"]
    print("%s\t%s" % (config["family"], params))
  else:
    sys.exit(__doc__)


if __name__ == "__main__":
  main()
