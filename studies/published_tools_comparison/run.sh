#!/bin/bash
# Published tools: flucut's marker and cleavage-site calls against
# FluMut, Nextclade and the cleavage-site script of Nextstrain, on the
# IRMA consensus of every sample (see README.md). Nothing is assembled and
# flucut is not run: its calls are read from its output named by the
# dataset.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   inputs      the consensus of every sample as FASTA (work/input/), and
#               flucut's calls (results/flucut_*_calls.tsv, samples.tsv)
#   flumut      FluMut's residue at every position of its database and its
#               checks (work/flumut/)
#   nextclade   Nextclade's H5 haemagglutinin dataset on the
#               haemagglutinin (work/nextclade/)
#   avian_flu   the cleavage-site script on the aligned and on the
#               unaligned haemagglutinin (work/cleavage/)
#   markers     flucut against the tools at the same positions:
#               results/agreement.tsv and the tables behind it
#   truncation  NS1-tail and PB1-F2 against FluMut's truncation check
#   cleavage    results/cleavage_comparison.tsv, cleavage_tally.tsv
#   coverage    results/coverage.tsv: the markers each tool is compared on
#   versions    results/versions.tsv, results/tools_environment.txt
#
# The dataset gives, per sample, the folder of flucut's output
# (flucut_summary.json) and of the IRMA run, in the columns the settings
# name; under tools: nextclade_dataset (a Nextclade dataset directory) and
# avian_flu (a clone of github.com/nextstrain/avian-flu); and, optionally,
# the resource consensus_markers (flucut's reader applied to the IRMA
# consensus: sample-runner's table of that name). The tools are those of
# the environment envs/published_tools.yml, at ../.conda/published_tools
# beside the repository unless PUBLISHED_TOOLS_ENV names another.

source "$(dirname "$0")/../lib/study.sh"
STEPS=(inputs flumut nextclade avian_flu markers truncation cleavage
  coverage versions)

study_requirements() {
  [ -n "$SETTINGS" ] || die "no settings file"
  dataset_require "sample,$(settings_get columns.flucut),$(settings_get \
    columns.irma)" "" nextclade_dataset,avian_flu
  TOOLS_ENV=${PUBLISHED_TOOLS_ENV:-$(dirname "$REPO")/.conda/published_tools}
  local tool
  for tool in flumut nextclade augur mafft; do
    [ -x "$TOOLS_ENV/bin/$tool" ] ||
      die "no $tool in $TOOLS_ENV: create the environment from" \
          "envs/published_tools.yml, or set PUBLISHED_TOOLS_ENV"
  done
  export TOOLS_ENV
}

script() { "$PYTHON" "$STUDY_DIR/scripts/$1" "${@:2}"; }

# the tools' own Python (FluMut's API, the cleavage-site script)
tools_python() { "$TOOLS_ENV/bin/python" -I "$@"; }

# the options that name flucut's reader of the consensus, if the dataset
# gives it
consensus_options() {
  local table
  table=$("$PYTHON" -m studylib.dataset get "$DATASET" \
    resources.consensus_markers 2> /dev/null) || return 0
  echo "--consensus-markers $table"
}

step_inputs() {
  mkdir -p "$OUT/work/input"
  dataset_samples "sample,$(settings_get columns.flucut),$(settings_get \
    columns.irma)" > "$OUT/work/input/sample_folders.tsv"
  script collect_inputs.py "$OUT/work/input/sample_folders.tsv" "$SETTINGS" \
    "$OUT/work/input" "$OUT/results"
}

step_flumut() {
  rm -rf "$OUT/work/flumut"
  mkdir -p "$OUT/work/flumut"
  tools_python "$STUDY_DIR/scripts/flumut_positions.py" \
    "$OUT/work/input/all_consensus.fasta" "$OUT/work/flumut/positions.tsv" \
    "$OUT/work/flumut/checks.tsv"
}

step_nextclade() {
  local out=$OUT/work/nextclade
  rm -rf "$out"
  mkdir -p "$out"
  "$TOOLS_ENV/bin/nextclade" run --input-dataset \
    "$(dataset_tool nextclade_dataset)" --output-tsv "$out/nextclade.tsv" \
    --output-translations "$out/nextclade.cds_{cds}.translation.fasta" \
    --jobs "$THREADS" --quiet "$OUT/work/input/ha_consensus.fasta" \
    > "$out.log" 2>&1
  echo "Nextclade: $(($(wc -l < "$out/nextclade.tsv") - 1)) sequences"
}

step_avian_flu() {
  local out=$OUT/work/cleavage avian kind source
  avian=$(dataset_tool avian_flu)
  rm -rf "$out"
  mkdir -p "$out"
  export PATH=$TOOLS_ENV/bin:$PATH
  augur align --sequences "$OUT/work/input/ha_consensus.fasta" \
    --reference-sequence "$avian/$(settings_get cleavage.reference)" \
    --output "$out/aligned.fasta" --remove-reference \
    --nthreads "$THREADS" > "$out/augur.log" 2>&1
  for kind in aligned raw; do
    source=$out/aligned.fasta
    [ "$kind" = raw ] && source=$OUT/work/input/ha_consensus.fasta
    tools_python "$avian/$(settings_get cleavage.script)" \
      --alignment "$source" --furin_site_motif "$out/${kind}_furin.json" \
      --cleavage_site_sequence "$out/${kind}_seq.json"
  done
}

step_markers() {
  # shellcheck disable=SC2046
  script compare_markers.py "$SETTINGS" "$OUT/work" "$OUT/results" \
    $(consensus_options)
}

step_truncation() {
  # shellcheck disable=SC2046
  script truncation_markers.py "$SETTINGS" "$OUT/work" "$OUT/results" \
    $(consensus_options)
}

step_cleavage() {
  # shellcheck disable=SC2046
  script compare_cleavage.py "$SETTINGS" "$OUT/work" "$OUT/results" \
    $(consensus_options)
}

step_coverage() {
  script coverage_table.py "$SETTINGS" "$OUT/results"
}

step_versions() {
  local bin=$TOOLS_ENV/bin avian data
  avian=$(dataset_tool avian_flu)
  data=$(dataset_tool nextclade_dataset)
  {
    echo -e "item\tvalue"
    echo -e "flumut\t$("$bin/flumut" --all-versions | tr '\n' ' ')"
    echo -e "nextclade\t$("$bin/nextclade" --version)"
    echo -e "nextclade_dataset\t$data"
    "$PYTHON" -c 'import json, sys
d = json.load(open(sys.argv[1]))
print("nextclade_dataset_tag\t" + d.get("version", {}).get("tag", ""))' \
      "$data/pathogen.json"
    echo -e "augur\t$("$bin/augur" --version 2>&1)"
    echo -e "mafft\t$("$bin/mafft" --version 2>&1)"
    echo -e "avian_flu\t$avian"
    echo -e "avian_flu_commit\t$(git -C "$avian" rev-parse HEAD \
      2> /dev/null || echo unknown)"
    echo -e "tools_environment\t$TOOLS_ENV"
  } > "$OUT/results/versions.tsv"
  if command -v conda > /dev/null; then
    conda list -p "$TOOLS_ENV" --export > "$OUT/results/tools_environment.txt"
  else
    ls "$TOOLS_ENV/conda-meta" | sed -n 's/\.json$//p' \
      > "$OUT/results/tools_environment.txt"
  fi
}

study_main "$@"
