#!/bin/bash
# The result tables (tables/*.tsv), from the outputs of the simulated runs,
# run_timings.sh and run_public.sh.
set -euo pipefail
cd "$(dirname "$0")"
. ./env.sh
B=/home/baia/prj/flucut/code/benchmark
T=tables
mkdir -p $T
S=simulated

# simulated reads: read-level scores of every tool, and the consensus
first=1
for set in tools tools_barcoded; do
  awk -v s=${set/tools/reads} -v first=$first -F'\t' -v OFS='\t' \
    'NR == 1 { if (first) print "set", $0; next }
     { sub(/reads_barcoded/, "with_barcodes", s)
       sub(/^reads$/, "without_barcodes", s); print s, $0 }' \
    $S/$set/reads.tsv
  first=0
done > $T/simulated_reads.tsv
first=1
for set in tools tools_barcoded; do
  name=without_barcodes; [ $set = tools ] || name=with_barcodes
  awk -v s=$name -v first=$first -F'\t' -v OFS='\t' \
    'NR == 1 { if (first) print "set", $0; next } { print s, $0 }' \
    $S/$set/consensus.tsv
  first=0
done > $T/simulated_consensus_by_segment.tsv
{
  printf 'set\trun\tsegments\tmissing_5\tmissing_3\textra_5\textra_3\t'\
'errors\tambiguous\tn_bases\tcodon\n'
  for set in tools tools_barcoded; do
    name=without_barcodes; [ $set = tools ] || name=with_barcodes
    awk -F'\t' -v OFS='\t' -v s=$name '
      NR == FNR { codon[$1] = $2; next }
      FNR > 1 && $3 != "NA" { r = $1; if (!(r in n)) order[++k] = r; n[r]++
        m5[r] += $5; m3[r] += $6; x5[r] += $7; x3[r] += $8
        e[r] += $9 + $10 + $11; a[r] += $12; nb[r] += $14 }
      END { for (i = 1; i <= k; i++) { r = order[i]
        print s, r, n[r], m5[r], m3[r], x5[r], x3[r], e[r], a[r], nb[r],
              codon[r] } }' \
      $S/$set/site.tsv $S/$set/consensus.tsv
  done
} > $T/simulated_consensus.tsv

# IRMA checks, low coverage, flucut by its options
paste <(cut -f1,2 $S/irma_checks/consensus.tsv) \
  <(cut -f3- $S/irma_checks/consensus.tsv) \
  > $T/irma_checks_consensus_by_segment.tsv
cp $S/irma_checks/site.tsv $T/irma_checks_codon.tsv
cp $S/low_coverage/coverage.tsv $T/low_coverage.tsv
first=1
for d in $S/flucut_options/*; do
  awk -v s=$(basename $d) -v first=$first -F'\t' -v OFS='\t' \
    'NR == 1 { if (first) print "reads", $0; next } { print s, $0 }' \
    $d/flucut_options.tsv
  first=0
done > $T/flucut_options.tsv
{
  printf 'reads\tflucut\tprimer_error_rate\tmax_errors\n'
  for d in $S/flucut_options/*; do
    for l in default r-off r-off-a genome; do
      sed -n 's/.*Error rate of the primer alignments.*: \([0-9.]*%\); '\
'errors in a primer: \([0-9]*%\).*/\1\t\2/p' \
        $d/$l.log | sed "s/^/$(basename $d)\t$l\t/"
    done
  done
} > $T/flucut_auto_errors.tsv

# time and memory
if ls timings/reads_32000*_run1/speed.tsv > /dev/null 2>&1; then
  python3 -I - timings > $T/speed_32000_reads.tsv <<'PY'
import glob, statistics, sys
print("reads\ttool\twall_s_median\tcpu_s_median\tpeak_mb_median\twall_s_runs")
for kind, name in (("reads_32000_run", "without_barcodes"),
                   ("reads_32000_barcoded_run", "with_barcodes")):
  rows, order = {}, []
  for path in sorted(glob.glob("%s/%s[0-9]/speed.tsv" % (sys.argv[1], kind))):
    for line in list(open(path))[1:]:
      tool, wall, cpu, mb = line.split()
      if tool not in rows:
        order.append(tool)
      rows.setdefault(tool, []).append((float(wall), float(cpu), float(mb)))
  for tool in order:
    w, c, m = zip(*rows[tool])
    print("%s\t%s\t%.2f\t%.2f\t%.0f\t%s" % (
        name, tool, statistics.median(w), statistics.median(c),
        statistics.median(m), " ".join("%.2f" % x for x in w)))
PY
fi
[ -s timings/run_scale.tsv ] && cp timings/run_scale.tsv $T/speed_run_scale.tsv

# public runs
P=public_runs
ls $P/*/consensus.tsv > /dev/null 2>&1 || exit 0
for f in speed bases codons consensus; do
  awk 'FNR > 1 || NR == 1' $P/*/$f.tsv > $T/public_$f.tsv
done
args=()
for d in $P/SRR*; do
  r=$(basename $d)
  for v in flucut flucut-isolate flucut-references; do
    [ -s $d/$v/flucut_summary.json ] &&
      args+=("$r:$v=$d/$v/flucut_summary.json")
  done
done
python3 -I $B/read_origins.py "${args[@]}" \
  | sed '1s/^label/run:flucut/; s/:/\t/' > $T/public_read_origins.tsv
python3 -I $B/read_origins.py --sites 5 "${args[@]}" \
  | sed '1s/^label/run:flucut/; s/:/\t/' > $T/public_internal_sites.tsv
# the reads over the codon of the site, by tool: those of amplicons started
# upstream (spanning, with the template codon) and those starting at the
# site (primed, with the codon of the primer), both strands
awk -F'\t' -v OFS='\t' '
  NR == 1 { next }
  { k = $1 "\t" $2; if (!(k in seen)) { seen[k] = 1; order[++n] = k } }
  $3 == "spanning" && $4 == "ATA" { up[k] += $6 }
  $3 == "spanning" && $4 == "AAA" { upa[k] += $6 }
  $3 == "primed" && $4 == "AAA" { at[k] += $6 }
  END { print "run", "reads", "spanning_ATA", "spanning_AAA", "primed_AAA"
        for (i = 1; i <= n; i++) { k = order[i]
          print k, up[k] + 0, upa[k] + 0, at[k] + 0 } }' \
  $T/public_codons.tsv > $T/public_site_reads.tsv
