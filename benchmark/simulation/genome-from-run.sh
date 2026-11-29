#!/bin/bash
# A genome of influenza A read from the reads of a sequencing run, for
# the simulation: the reads trimmed by cutadapt (the untailed primer
# cores, every primer base removed) and, as a check, by flucut, each
# assembled by IRMA FLU-minion with the reference elongation; then
# genome_from_run.py adds the conserved termini to the cutadapt
# consensus and compares it with the flucut one.
#
# Usage: benchmark/simulation/genome-from-run.sh <reads.fastq.gz> <name>
#          <outdir> <IRMA> [<threads>]
# cutadapt, flucut and a python3 with edlib in the PATH.
# Output: <outdir>/genome.fasta, <outdir>/check.tsv (see
# genome_from_run.py), and the trimmings and IRMA runs they come from.

set -euo pipefail
reads=$1 name=$2 out=$3 irma=$4 threads=${5:-4}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$out/trim_cutadapt"
printf 'SKIP_E=0\n' > "$out/irma_elongation.sh"
if [ ! -s "$out/trim_cutadapt/reads.fastq.gz" ]; then
  cutadapt -j "$threads" -e 0.15 --revcomp -n 2 -m 50 -g AGCRAAAGCAGG \
    -a CCTTGTTTCTACT -o "$out/trim_cutadapt/reads.fastq.gz" "$reads" \
    > "$out/trim_cutadapt/cutadapt.log"
  rm -rf "$out/trim_flucut"
  flucut -q -j "$threads" -o "$out/trim_flucut" "$reads"
fi
for arm in cutadapt flucut; do
  if [ ! -d "$out/irma_$arm/amended_consensus" ]; then
    rm -rf "${out:?}/irma_$arm"
    trimmed=$(ls "$out/trim_$arm"/*.fastq.gz)
    NSLOTS=$threads "$irma" FLU-minion "$trimmed" "$out/irma_$arm" \
      -c "$out/irma_elongation.sh" > "$out/irma_$arm.log" 2>&1
  fi
done
python3 -I "$here/genome_from_run.py" "$name" "$out/irma_cutadapt" \
  "$out/irma_flucut" "$out/genome.fasta" "$out/check.tsv"
