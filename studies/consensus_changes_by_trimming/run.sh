#!/bin/bash
# Consensus changes by trimming: the positions at which trimming the
# primers changes the IRMA consensus of a run, and the evidence of the
# reads at each that internal priming of the left (Uni12) primer causes
# it (see README.md). Nothing is trimmed, mapped or assembled: the
# evaluation reads the trimmings, mappings and IRMA runs the dataset
# gives.
#
# Usage:
#   run.sh [--settings <settings.yaml>] <dataset.yaml> <output-dir> [step ...]
#
#   consensus    the positions where the consensus of an arm differs from
#                that of the untrimmed reads, the residues that change,
#                the consensus against the isolate's records
#   read_groups  the untrimmed reads covering each position, by where
#                their amplicon starts, and the base they carry
#   flucut       the internal priming sites flucut reports near each
#                position, and its classes of the reads there
#   primer       the left primer against the consensus at each position
#                and against the start of the reads at each site; the base
#                of the other genomes at each position
#   pileup       the positions of the whole genome where trimming changes
#                the share of a base, with their read groups
#   summary      one row per position, from the tables above
#   counts       runs and positions changed, by platform and influenza
#                virus, from the tables above
#
# The dataset gives, per run: sample, isolate_path, and the files of the
# untrimmed reads and of each arm (trimmings_dir, or a column for each
# file); and the resources trimmings and left_primer (complete_genome,
# optional).

source "$(dirname "$0")/../lib/study.sh"
STEPS=(consensus read_groups flucut primer pileup summary counts)

study_requirements() {
  dataset_require sample,isolate_path trimmings,left_primer
}

scripts() { cd "$STUDY_DIR/scripts"; }

step_consensus() {
  local r=$OUT/results
  scripts
  "$PYTHON" consensus_differences.py > "$r/consensus_differences.tsv"
  "$PYTHON" protein_differences.py > "$r/protein_differences.tsv"
  "$PYTHON" consensus_vs_record.py > "$r/consensus_vs_record.tsv"
}

step_read_groups() {
  local r=$OUT/results
  scripts
  "$PYTHON" read_groups.py "$r/consensus_differences.tsv" \
    > "$r/read_groups.tsv"
  "$PYTHON" read_groups.py --offsets "$r/consensus_differences.tsv" \
    > "$r/start_offsets.tsv"
}

step_flucut() {
  local r=$OUT/results
  scripts
  "$PYTHON" flucut_reported_sites.py "$r/consensus_differences.tsv" \
    > "$r/flucut_reported_sites.tsv"
  "$PYTHON" flucut_site_reads.py "$r/consensus_differences.tsv" \
    > "$r/flucut_site_reads.tsv"
}

step_primer() {
  local r=$OUT/results
  scripts
  "$PYTHON" site_primer_similarity.py "$r/consensus_differences.tsv" \
    > "$r/site_primer_similarity.tsv"
  "$PYTHON" read_prefix_primer_errors.py "$r/flucut_reported_sites.tsv" \
    > "$r/read_prefix_primer_errors.tsv"
  "$PYTHON" other_isolates.py "$r/consensus_differences.tsv" \
    > "$r/other_isolates.tsv"
}

step_pileup() {
  local r=$OUT/results
  scripts
  "$PYTHON" pileup_changes.py > "$r/pileup_changes.tsv"
  "$PYTHON" read_groups.py "$r/pileup_changes.tsv" \
    > "$r/read_groups_pileup_positions.tsv"
}

step_summary() {
  local r=$OUT/results
  scripts
  "$PYTHON" summary_by_position.py "$r" > "$r/summary_by_position.tsv"
}

step_counts() {
  local r=$OUT/results
  scripts
  "$PYTHON" change_counts.py "$r" > "$r/change_counts.tsv"
}

study_main "$@"
