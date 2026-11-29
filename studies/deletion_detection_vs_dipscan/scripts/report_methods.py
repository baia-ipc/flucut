"""The methods section of the report: how each tool was run and how the
counts are made. The programs are those recorded by the steps
(results/tools.tsv)."""

import os

import pandas as pd

from report_html import esc


def tools(results: str) -> dict[str, str]:
  """{tool: description} from results/tools.tsv, if written"""
  path = os.path.join(results, "tools.tsv")
  if not os.path.exists(path):
    return {}
  table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
  return dict(zip(table["tool"], table["version"]))


def methods(results: str) -> str:
  versions = tools(results)
  dipscan = esc(versions.get("dipscan", "not recorded"))
  flucut = esc(versions.get("flucut", "not recorded"))
  return f"""
<p><b>Tools.</b> DIPScan ({dipscan}), run unchanged with Nextflow and
apptainer (profiles <code>standard,apptainer</code>), all samples of a
subset in one run; the consensus correction only where the samples of a
subset name one consensus. flucut ({flucut}), with the options of the
sample (<code>flucut_options</code>) and <code>--by-category --deletions
keep</code>, the two read files of a sample as two inputs, with the
reference genome DIPScan uses for the sample (<code>-r</code>), its
records labelled with their type and segment
(<code>scripts/label_references.py</code>).</p>
<p><b>Truth.</b> The deletions table of the dataset gives the deleted
bases of each genome. Positions on the reference genome are compared
with what the tools report; positions known only on the consensus of a
sample are shown but left out of the summaries. A junction counts as
the simulated one when both its ends are within 20 nt of it.</p>
<p><b>Counts.</b> DIPScan's junction reads: its table of all breakpoint
pairs. flucut's deletion reads at the junction: the reads of its class
<code>deletion</code> whose alignment in DIPScan's BAM has that
junction; flucut does not write where a read without primer lies.
flucut's junction position: the gap in the depth of its deletion reads
in the JSON report. "Selected" for DIPScan is its own selection; flucut
makes no call, so thresholds of 1, 10 and 100 reads are shown.</p>"""
