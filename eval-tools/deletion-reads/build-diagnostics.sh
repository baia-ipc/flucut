#!/bin/bash
# Build flucut at a commit with the junction diagnostics: every read whose
# two ends lie on one reference and whose template is at least 15 bases
# shorter than the distance between them is searched for a junction,
# and one line per such read is written to the standard error:
#
#   JDIAG  read  part  reference  category  template_len  distance  gap
#          differences  aligned  found  left_to  right_from
#
# category and found are flucut's own decisions, unchanged (the reads
# written are those of the commit); gap, differences and aligned are of
# the best split found (locate_by_alignment() in src/seq/reads/junction.c),
# accepted or not; left_to and right_from are its flanks on the
# reference. Every rule with a floor of at least 15 bases can then be
# scored from these lines without running flucut again.
#
# Usage: build-diagnostics.sh <flucut repository> <commit> <directory>
set -euo pipefail
repo=$1 commit=$2 dir=$3
here=$(cd "$(dirname "$0")" && pwd)
git clone -q "$repo" "$dir"
git -C "$dir" checkout -q "$commit"
git -C "$dir" apply "$here/junction-diagnostics.patch"
make -C "$dir" > "$dir.build.log" 2>&1
echo "$dir/bin/flucut"
