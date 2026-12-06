"""Tests of the trimmer benchmark's tables: the configurations, the
choice of the tuned parameters, the summaries and the LaTeX helpers."""

import importlib.util
import os
import subprocess
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "scripts")
sys.path.insert(0, SCRIPTS)


def load(name):
  """a script of the benchmark as a module (by its path: another
  evaluation has a summarise.py too)"""
  spec = importlib.util.spec_from_file_location(
      "trimmers_" + name, os.path.join(SCRIPTS, name + ".py"))
  module = importlib.util.module_from_spec(spec)
  spec.loader.exec_module(module)
  return module


configs = load("configs")
manuscript_tables = load("manuscript_tables")
summarise = load("summarise")


def write(path, text):
  with open(path, "w") as f:
    f.write(textwrap.dedent(text))


CONFIGS = """\
    # comment
    name\tfamily\tparams\tkinds\tupper\tlabel
    flucut\tflucut\t\tall\t0\tflucut
    cut-a\tcutadapt\ttuned:anchor=1\tplain\t0\tcutadapt, anchored
    cut-u\tcutadapt\ttuned:anchor=0\tall\t0\tcutadapt, unanchored
    flucut-e\tflucut\topts='-e 0.2'\textra\t0\tflucut, -e 0.2
    """


def test_configs_kinds_and_restriction(tmp_path):
  write(tmp_path / "configs.tsv", CONFIGS)
  rows = configs.read_tsv(str(tmp_path / "configs.tsv"))
  assert [c["name"] for c in rows if configs.runs_on(c, "flanks")] == \
      ["flucut", "cut-u"]
  assert [c["name"] for c in rows if configs.runs_on(c, "plain")] == \
      ["flucut", "cut-a", "cut-u"]
  allowed = configs.restriction("tuned:anchor=1 e=0.1|0.2")
  assert allowed == {"anchor": {"1"}, "e": {"0.1", "0.2"}}
  assert configs.matches("anchor=1 e=0.2 O=3", allowed)
  assert not configs.matches("anchor=0 e=0.2", allowed)


def test_choose_tuned(tmp_path):
  write(tmp_path / "configs.tsv", CONFIGS)
  cols = ["template_removed", "template_lost", "primer_kept", "flank_kept",
          "internal_kept"]
  lines = ["kind\tgenome\tfamily\tparams\t" + "\t".join(cols)]
  # summed over the genomes, anchor=1 e=0.1 misplaces 6 bases, anchor=1
  # e=0.2 5 (chosen for cut-a), anchor=0 e=0.2 4 (chosen for cut-u)
  for genome, sets in (("far", [("anchor=1 e=0.1", 3), ("anchor=1 e=0.2", 2),
                                ("anchor=0 e=0.2", 2)]),
                       ("near", [("anchor=1 e=0.1", 3), ("anchor=1 e=0.2", 3),
                                 ("anchor=0 e=0.2", 2)])):
    for params, n in sets:
      lines.append("plain\t%s\tcutadapt\t%s\t%d\t0\t0\t0\t0"
                   % (genome, params, n))
  write(tmp_path / "scores.tsv", "\n".join(lines) + "\n")
  out = subprocess.run(
      [sys.executable, os.path.join(SCRIPTS, "choose_tuned.py"),
       str(tmp_path / "configs.tsv"), str(tmp_path / "scores.tsv")],
      capture_output=True, text=True, check=True).stdout
  chosen = {r.split("\t")[0]: r.split("\t")[3]
            for r in out.splitlines()[1:]}
  assert chosen == {"cut-a": "anchor=1 e=0.2", "cut-u": "anchor=0 e=0.2"}


def test_spread():
  assert summarise.spread([3, 1, 2]) == [2, 1, 3]
  assert summarise.spread([1, 2]) == [1.5, 1, 2]
  assert summarise.spread([0.1, 0.3]) == [0.2, 0.1, 0.3]


def test_latex_helpers():
  assert manuscript_tables.tex("a_b 5% --x") == r"a\_b 5\% -{}-x"
  assert manuscript_tables.num("1234") == "1,234"
  assert manuscript_tables.num("NA") == "--"
  assert manuscript_tables.percent(0.896) == "89.6"
  assert manuscript_tables.percent(0.92) == "92"
  assert manuscript_tables.joined(["a"]) == "a"
  assert manuscript_tables.joined(["a", "b", "c"]) == "a, b and c"
  assert manuscript_tables.model(
      "Intel(R) Xeon(R) Gold 6154 CPU @ 3.00GHz") == "Intel Xeon Gold 6154"


class Release:
  """what flucut_release reads of a study: its settings and versions"""

  def __init__(self, release):
    self.settings = {"manuscript": {"flucut_release": release}}

  def v(self, item):
    return {"flucut_version": "flucut 0.1"}.get(item, "NA")


def test_flucut_release_from_the_settings_or_the_build():
  assert manuscript_tables.flucut_release(Release("1.0")) == "flucut 1.0"
  assert manuscript_tables.flucut_release(Release("")) == "flucut 0.1"
  assert manuscript_tables.flucut_release(Release(None)) == "flucut 0.1"
