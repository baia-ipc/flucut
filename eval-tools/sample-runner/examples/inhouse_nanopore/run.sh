#!/bin/bash
# Commands that regenerate reports of the stored results with pinned
# flucut builds (see README.md); run from anywhere.
#
#   workflow/run.sh flucut-batches      flucut on the analysed barcodes of
#                                       each run, for the run reports
#                                       (results/RUN/flucut_batch/)
#   workflow/run.sh flucut-subtypes [args]
#                                       name the subtype of every sample with
#                                       flucut (--flucut, --references)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
env=.conda/analysis/bin
unset PYTHONTZPATH
mkdir -p results/logs

case "${1:-}" in
  flucut-batches)
    # flucut once on the analysed barcodes of each run, for the combined
    # reports of the runs (results/RUN/flucut_batch/)
    shift
    "$env/python" -W ignore workflow/scripts/flucut_batches.py -v "$@" \
      2>&1 | tee -a results/logs/flucut_batches.log
    ;;
  flucut-subtypes)
    shift
    "$env/python" -W ignore workflow/scripts/flucut_subtypes.py -v "$@" \
      2>&1 | tee results/logs/flucut_subtypes.log
    ;;
  *)
    sed -n '2,10p' "$0"; exit 1 ;;
esac
