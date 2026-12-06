"""Methods section of the report: tool versions and how the site is
read, from the dataset file, the settings and the outputs at build
time."""

import json
import os
import platform
import subprocess

import pandas as pd

import study_context as ctx
from report_html import esc


def _run(cmd):
  try:
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    return (out.stdout or out.stderr).strip().splitlines()[0]
  except (OSError, IndexError, subprocess.TimeoutExpired):
    return "unknown"


def irma_version(first):
  """IRMA's version and module from the run_info.txt of the IRMA run
  of the first sample (its row in the dataset)."""
  info = os.path.join(first["irma_dir"], "logs", "run_info.txt")
  if not os.path.exists(info):
    return "IRMA"
  table = pd.read_csv(info, sep="\t", header=None, dtype=str)
  values = dict(zip(table[1], table[2]))
  return (f"IRMA {values.get('VERSION', '?')} "
          f"({values.get('IRMA_CORE_VERSION', '')}), module "
          f"{values.get('MODULE_CONFIG', '?')}, parameter file "
          f"\"{values.get('PARAM_FILE_NAME', '?')}\" "
          f"{values.get('PARAM_FILE_VERSION', '')}")


def flucut_version(first, ds, done):
  """flucut's version and build: from the record the flucut step of
  sample-runner wrote beside the first sample's output (flucut_build.json),
  else from the program the dataset names."""
  path = os.path.join(first.get("flucut_dir") or "", "flucut_build.json")
  if os.path.exists(path):
    with open(path) as handle:
      record = json.load(handle)
    commit = record.get("commit")
    return (f"{record.get('version', 'flucut')}, build {record['build']}"
            + (f" (commit {commit})" if commit else ""))
  if "flucut" in (ds.meta.get("tools") or {}):
    return (f"{_run([ds.get('tools.flucut'), '--version'])}, "
            f"commit {done.get('flucut_commit', 'not given')}")
  return ""


def versions(first):
  """The tools of the samples' processing, as the dataset names them."""
  ds = ctx.dataset()
  done = ds.meta.get("processed_with") or {}
  pipeline = ds.meta.get("pipeline") or {}
  out = {}
  flucut = flucut_version(first, ds, done)
  if flucut:
    out["flucut"] = flucut
  out["IRMA"] = irma_version(first)
  out["markers"] = (f"the table of flucut, metadata/markers.yaml of "
                    f"the repository at "
                    f"{str(pipeline.get('markers_commit', 'HEAD'))[:7]}")
  out["Python (analysis)"] = platform.python_version()
  return out


def reading_text():
  """How the site is read, from pipeline.site of the dataset."""
  spec = ctx.site_spec()
  true, primed = ctx.residues()
  t_codon, p_codon = ctx.codons()
  window = spec.get("primer_window", 8)
  first, last = spec["motif"]
  primer = ctx.settings().get("primer", "the primer")
  return f"""
<p><b>Reading the site.</b> The site is the codon of aa {spec['residue']}
of {spec['gene']} (Met = 1; protein motif at aa {first}–{last}). Each
IRMA consensus of {spec['gene']} is aligned to the coding sequence of the
reference {esc(spec.get('record', ''))}, so the codon is found even after
insertions or deletions. The <b>call</b> is the amino acid of that codon
in IRMA's amended consensus, which is what would be reported. Where IRMA
masks the codon with N (too few supporting reads), there is no call. The
<b>read counts</b> are the reads of IRMA's alignment (BAM) that cover the
codon, split by the codon they carry ({p_codon} = {primed},
{t_codon} = {true}). A read <b>starts at the primer site</b> when its
alignment begins at most {window} bases before the codon: such reads were
primed by {esc(primer)} inside {spec['gene']}, and the primer's bases put
{p_codon} in the codon. The <b>origin of the consensus at the site</b> is
<i>primer</i> when at least half of the reads covering the codon start at
the primer site, and <i>reads</i> otherwise.</p>

<p><b>Baselines.</b> The baseline is IRMA on the raw reads, which does not
depend on flucut, in the directory of each sample.</p>
"""


def methods_html(first, n_samples, n_porechop, selection=""):
  ds = ctx.dataset()
  pipeline = ds.meta.get("pipeline") or {}
  tools = "".join(f"<li><b>{esc(k)}</b>: {esc(v)}</li>"
                  for k, v in versions(first).items())
  threads = pipeline.get("threads") or {}
  return f"""
<p><b>Data.</b> The samples are those of the dataset
<code>{esc(ds.name)}</code>: {esc(' '.join(
    str(ds.meta.get('description', '')).split()))} The sheet rows reported
as the primed residue are <b>artefact samples</b>, rows reported as the
true residue are <b>controls</b>. One sample is one barcode of one run
({n_samples} samples; {n_porechop} with Porechop-demultiplexed reads).</p>
{selection}

<p><b>Tools.</b></p><ul>{tools}</ul>

<p><b>Processing.</b> Each sample was processed by eval-tools/sample-runner
(flucut, IRMA on the raw reads and on the reads flucut wrote, the
classifier's mapping, the site and the whole-genome comparison), with IRMA's
module {esc(pipeline.get('irma_module', ''))} and its default
parameters; threads: {esc(threads)}. This report reads those outputs.</p>
{reading_text()}"""
