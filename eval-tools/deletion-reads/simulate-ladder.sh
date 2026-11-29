#!/bin/bash
# Simulated reads of genomes with internal deletions of increasing length,
# at several error rates, run through a flucut built with the junction
# diagnostics (build-diagnostics.sh).
#
# Usage: simulate-ladder.sh <step> <outdir> [options of the step]
#
#   genomes <outdir> <seed> <genome.fasta>...
#       <outdir>/genomes/: each genome with a deletion of every length of
#       LENGTHS in every segment (deletion-reads make-genomes), and the
#       complete genomes copied
#   samples <outdir> <seed>
#       <outdir>/samples.tsv: one sample per genome, deletion length (or
#       none: the complete genome) and error rate of RATES, each with its
#       own seed
#   run <outdir> <flucut> [jobs]
#       for every sample: the reads (read-simulation simulate),
#       then flucut; kept: reads.fastq.gz, truth.tsv.gz,
#       classes.tsv.gz (read, flucut's category) and junctions.tsv.gz
#       (the diagnostic lines). A sample with classes.tsv.gz is skipped.
#
# The reads: whole amplicons of every segment (READS_DI per segment of a
# genome with deletions, READS_FULL of a complete genome), no internal
# priming, the simulator's errors at the mean rate of the sample.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
READ_SIMULATION=${READ_SIMULATION:-
  $here/../../eval-tools/read-simulation/read-simulation}
PY=${PY:-python3}
LENGTHS=${LENGTHS:-10,15,20,25,30,40,50,60,70,80,100,120,150,200,250,300}
RATES=${RATES:-0.01 0.02 0.04 0.06 0.08 0.12}
READS_DI=${READS_DI:-100}
READS_FULL=${READS_FULL:-300}

step=$1 out=$2
shift 2
case $step in
  genomes)
    seed=$1; shift
    mkdir -p "$out/genomes"
    $PY -I "$here/deletion-reads" make-genomes "$out/genomes" "$LENGTHS" \
      "$seed" "$@"
    for g in "$@"; do
      cp "$g" "$out/genomes/$(basename "$g" | cut -d. -f1).full.fasta"
    done ;;
  samples)
    seed=$1
    $PY -I - "$out" "$seed" "$LENGTHS" $RATES <<'EOF' > "$out/samples.tsv"
import os, random, sys
out, seed, lengths, rates = sys.argv[1], int(sys.argv[2]), \
    sys.argv[3].split(","), sys.argv[4:]
rng = random.Random(seed)
genomes = sorted({f.split(".")[0] for f in os.listdir(out + "/genomes")
                  if f.endswith(".full.fasta")})
print("sample\tgenome\tdeletion\terror_rate\tseed")
for g in genomes:
  for d in ["none"] + lengths:
    for r in rates:
      name = f"{g}_{'full' if d == 'none' else 'del' + d}_e{r}"
      print(f"{name}\t{g}\t{d}\t{r}\t{rng.randrange(2**31)}")
EOF
    ;;
  run)
    flucut=$1 jobs=${2:-8}
    export here out flucut READ_SIMULATION PY READS_DI READS_FULL
    one() {
      IFS=$'\t' read -r name genome deletion rate seed <<< "$1"
      dest=$out/samples/$name
      [ -s "$dest/classes.tsv.gz" ] && return 0
      mkdir -p "$dest"
      tmp=$(mktemp -d "${TMPDIR:-/tmp}/ladder.XXXXXX")
      if [ "$deletion" = none ]; then
        fasta=$out/genomes/$genome.full.fasta prefix=full_ n=$READS_FULL
      else
        fasta=$out/genomes/$genome.del$deletion.fasta prefix=di_ n=$READS_DI
      fi
      $PY -I "$READ_SIMULATION" simulate "$fasta" "$tmp/sim" \
        --reads-per-segment "$n" \
        --internal-share 0 --first-site --error-rate "$rate" \
        --seed "$seed" --read-prefix "$prefix" > /dev/null
      "$here/classify-reads.sh" "$flucut" "$tmp/sim/reads.fastq.gz" \
        "$tmp/out" 2
      mv "$tmp/sim/reads.fastq.gz" "$tmp/sim/truth.tsv.gz" \
        "$tmp"/out/*.gz "$tmp/out/flucut_summary.tsv" "$dest/"
      rm -rf "$tmp"
    }
    export -f one
    tail -n +2 "$out/samples.tsv" | xargs -P "$jobs" -d '\n' -I{} \
      bash -c 'one "{}"' ;;
  *) sed -n '2,25p' "$0"; exit 1 ;;
esac
