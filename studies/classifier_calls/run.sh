#!/bin/bash
# Classifier calls: Nextclade, VADR and FluMut on the consensus of the two
# arms of each pair (two IRMA runs of each sample), and the samples whose
# call differs between the arms (see README.md).
#
# Usage: run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir>
#               [step ...]
#
#   arms       results/arms.tsv: the IRMA run of each arm of each pair
#   sequences  the consensus of each arm, per consensus kind:
#              work/<kind>/fasta/, results/<kind>/segments.tsv
#   nextclade  clade, HA cleavage site, QC (work/<kind>/nextclade/)
#   vadr       annotation and validation of every segment
#              (work/<kind>/vadr/)
#   flumut     the markers of every sample (work/<kind>/flumut/)
#   calls      one call per sample and arm: results/<kind>/calls/
#   compare    what differs between the arms: results/<kind>/tables/
#   groups     the samples whose call differs, by platform and virus:
#              results/<kind>/tables/changes_by_group.tsv
#   crosstab   datasets with a table of changed positions only: those
#              positions beside the changed calls (results/<kind>/tables/)
#   figure     results/<kind>/classifier_changes.pdf and .png
#   versions   results/versions.tsv, results/classifiers_environment.txt
#
# The settings give the pairs (two dataset columns naming an IRMA run
# each) and the consensus kinds (amended, plain). The dataset names the
# Nextclade dataset and the VADR models under tools (nextclade_dataset,
# vadr_models). VADR and FluMut are those of the environment
# envs/classifiers.yml, at ../.conda/classifiers beside the repository
# unless CLASSIFIERS_ENV names another. Nextclade is that of the
# environment of published_tools_comparison (its envs/published_tools.yml),
# at ../.conda/published_tools/bin/nextclade unless NEXTCLADE names the
# program.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(arms sequences nextclade vadr flumut calls compare groups crosstab
  figure versions)

study_requirements() {
  [ -n "$SETTINGS" ] || die "no settings file"
  dataset_require sample "" nextclade_dataset,vadr_models
  CLASSIFIERS_ENV=${CLASSIFIERS_ENV:-$(dirname "$REPO")/.conda/classifiers}
  [ -x "$CLASSIFIERS_ENV/bin/flumut" ] ||
    die "no classifier environment at $CLASSIFIERS_ENV: create it from" \
        "envs/classifiers.yml, or set CLASSIFIERS_ENV"
  : "${NEXTCLADE:=$(dirname "$REPO")/.conda/published_tools/bin/nextclade}"
  [ -x "$NEXTCLADE" ] ||
    die "no Nextclade at $NEXTCLADE: create the environment" \
        "published_tools_comparison/envs/published_tools.yml, or set NEXTCLADE"
  export CLASSIFIERS_ENV NEXTCLADE
}

kinds() { settings_get consensus; }
script() { "$PYTHON" "$STUDY_DIR/scripts/$1" "${@:2}"; }

# the FASTA files of every arm: arm_fastas <kind> [ha|flumut]; without
# the second argument, the whole genome (for VADR); ha: the H5 HA
# (Nextclade); flumut: the influenza A segments (FluMut)
arm_fastas() {
  local f
  for f in "$OUT/work/$1/fasta"/*.fasta; do
    case $f in
      *.ha.fasta) [ "${2:-}" = ha ] && echo "$f" ;;
      *.flumut.fasta) [ "${2:-}" = flumut ] && echo "$f" ;;
      *) [ -n "${2:-}" ] || echo "$f" ;;
    esac
  done
}

step_arms() {
  script pair_arms.py "$DATASET" "$SETTINGS" "$OUT/results/arms.tsv" \
    "$OUT/work/pairs.tsv"
}

step_sequences() {
  local kind
  for kind in $(kinds); do
    rm -rf "$OUT/work/$kind/fasta"
    mkdir -p "$OUT/results/$kind"
    script consensus_fasta.py "$OUT/results/arms.tsv" \
      "$OUT/work/$kind/fasta" "$OUT/results/$kind/segments.tsv" \
      --consensus "$kind"
  done
}

step_nextclade() {
  local data kind fasta name out
  data=$(dataset_tool nextclade_dataset)
  for kind in $(kinds); do
    rm -rf "$OUT/work/$kind/nextclade"
    for fasta in $(arm_fastas "$kind" ha); do
      name=$(basename "$fasta" .ha.fasta)
      out=$OUT/work/$kind/nextclade/$name
      mkdir -p "$out"
      [ -s "$fasta" ] || { echo "$kind $name: no H5 HA"; continue; }
      # the table of calls, the alignment and the translations
      "$NEXTCLADE" run --input-dataset "$data" \
        --output-tsv "$out/nextclade.tsv" \
        --output-fasta "$out/nextclade.aligned.fasta" \
        --output-translations "$out/nextclade.cds_{cds}.fasta" \
        --jobs "$THREADS" --quiet "$fasta" > "$out.log" 2>&1
      echo "$kind $name: $(($(wc -l < "$out/nextclade.tsv") - 1)) sequences"
    done
  done
}

step_vadr() {
  local models kind fasta name out options
  models=$(dataset_tool vadr_models)
  options=$(settings_get vadr_options)
  for kind in $(kinds); do
    rm -rf "$OUT/work/$kind/vadr"
    mkdir -p "$OUT/work/$kind/vadr"
    for fasta in $(arm_fastas "$kind"); do
      name=$(basename "$fasta" .fasta)
      out=$OUT/work/$kind/vadr/$name
      echo "$kind $name: VADR on $(grep -c '^>' "$fasta") sequences"
      (
        # the variables VADR's conda activation sets
        set +u -a
        for s in "$CLASSIFIERS_ENV"/etc/conda/activate.d/*.sh; do . "$s"; done
        set -u +a
        PATH=$CLASSIFIERS_ENV/bin:$PATH
        # shellcheck disable=SC2086
        v-annotate.pl $options --cpu "$THREADS" --mdir "$models" \
          "$fasta" "$out" > "$out.log" 2>&1
      )
    done
  done
}

step_flumut() {
  local kind fasta name out
  for kind in $(kinds); do
    out=$OUT/work/$kind/flumut
    rm -rf "$out"
    mkdir -p "$out"
    for fasta in $(arm_fastas "$kind" flumut); do
      name=$(basename "$fasta" .flumut.fasta)
      [ -s "$fasta" ] || { echo "$kind $name: no influenza A"; continue; }
      # FluMut reads the sample and the segment from <sample key>_<segment>
      "$CLASSIFIERS_ENV/bin/flumut" -m "$out/$name.markers.tsv" \
        -M "$out/$name.mutations.tsv" -l "$out/$name.literature.tsv" \
        "$fasta" > "$out/$name.log" 2>&1
      echo "$kind $name: $(($(wc -l < "$out/$name.markers.tsv") - 1))" \
        "marker rows"
    done
  done
}

step_calls() {
  local kind
  for kind in $(kinds); do
    script parse_calls.py "$OUT/work/$kind" "$OUT/results/arms.tsv" \
      "$OUT/results/$kind/calls" \
      --polybasic "$(settings_get polybasic_min_basic 4)"
  done
}

step_compare() {
  local kind
  for kind in $(kinds); do
    script compare_arms.py "$OUT/results/$kind/calls" "$OUT/work/pairs.tsv" \
      "$OUT/results/$kind/tables"
    script arm_totals.py "$OUT/results/$kind/calls" \
      "$OUT/results/$kind/tables"
  done
}

step_groups() {
  local kind
  for kind in $(kinds); do
    script changes_by_group.py "$OUT/results/$kind" "$DATASET"
  done
}

# a resource of the dataset, or nothing if it gives none
optional_resource() {
  "$PYTHON" -m studylib.dataset get "$DATASET" "resources.$1" 2>/dev/null ||
    true
}

step_crosstab() {
  local changes markers kind
  changes=$(optional_resource consensus_changes)
  if [ -z "$changes" ]; then
    echo "the dataset gives no consensus_changes: nothing to do"
    return
  fi
  markers=$(optional_resource consensus_markers)
  for kind in $(kinds); do
    script cross_tabulate.py "$OUT/results/$kind/calls" \
      "$OUT/results/$kind/tables" "$OUT/work/pairs.tsv" "$changes" \
      ${markers:+"$markers"}
  done
}

step_figure() {
  local kind
  for kind in $(kinds); do
    script changes_figure.py "$OUT/results/$kind/tables" \
      "$OUT/work/pairs.tsv" "$OUT/results/$kind"
  done
}

step_versions() {
  local bin=$CLASSIFIERS_ENV/bin data models
  data=$(dataset_tool nextclade_dataset)
  models=$(dataset_tool vadr_models)
  {
    echo -e "item\tvalue"
    echo -e "nextclade\t$("$NEXTCLADE" --version)"
    echo -e "nextclade_dataset\t$data"
    "$PYTHON" -c 'import json, sys
d = json.load(open(sys.argv[1]))
a = d.get("attributes", {})
print("nextclade_dataset_tag\t" + d.get("version", {}).get("tag", ""))
print("nextclade_dataset_name\t" + a.get("name", ""))
print("nextclade_reference\t" + a.get("reference name", "") + " "
      + a.get("reference accession", ""))' "$data/pathogen.json"
    echo -e "vadr\t$(sed -n 's/^export VADRVERSION=//p' \
      "$CLASSIFIERS_ENV/etc/conda/activate.d/vadr.sh")"
    echo -e "vadr_models\t$models"
    echo -e "vadr_options\t$(settings_get vadr_options)"
    echo -e "flumut\t$("$bin/flumut" --all-versions)"
    echo -e "classifiers_environment\t$CLASSIFIERS_ENV"
  } > "$OUT/results/versions.tsv"
  if command -v conda > /dev/null; then
    conda list -p "$CLASSIFIERS_ENV" --export \
      > "$OUT/results/classifiers_environment.txt"
  else
    ls "$CLASSIFIERS_ENV/conda-meta" | sed -n 's/\.json$//p' \
      > "$OUT/results/classifiers_environment.txt"
  fi
}

study_main "$@"
