#!/bin/bash
# The tables of the datasets of one study folder pooled by group of
# datasets (groups.yaml): subtype, references and markers, and the
# markers the two sets call differently.
#
# Usage: combine.sh <study-results-dir> [<out-dir>]
#   <study-results-dir>  the folder holding one run.sh output per dataset
#                        (e.g. results/studies/reference_set_performance)
#   <out-dir>            default: <study-results-dir>/pooled
#
# The truth of the read ends is that of one dataset (the mapping tables),
# so those tables stay in its own results/ends/.

set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "$1")
out=${2:-$root/pooled}
repo=$(dirname "$(dirname "$here")")
export PYTHONPATH=$repo/studies/lib${PYTHONPATH:+:$PYTHONPATH}
python=${STUDIES_PYTHON:-$(dirname "$repo")/.conda/studies/bin/python}
cd "$here/scripts"
"$python" combine.py "$here/groups.yaml" "$root" "$out"
