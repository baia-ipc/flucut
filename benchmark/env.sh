# The programs of the benchmark, as the scripts of code/benchmark expect
# them (source this file).
#
# They live in one directory, each entry the program itself or a
# two-line launcher of the installed one. Set BENCHMARK_BIN to that
# directory; there is no default, because the programs are of the
# machine and not of the project. tools/README.md lists the ones
# installed here.
: "${BENCHMARK_BIN:?set BENCHMARK_BIN to the directory holding the benchmark programs (flucut, irma, irma-core, bbduk.sh, porechop_abi, barbell, samtools, minimap2, cutadapt, python3 with edlib)}"
export PATH=$BENCHMARK_BIN:$PATH      # python3 (with edlib), cutadapt
export FLUCUT=$BENCHMARK_BIN/flucut
export IRMA=$BENCHMARK_BIN/irma
export IRMA_CORE=$BENCHMARK_BIN/irma-core
export BBDUK=$BENCHMARK_BIN/bbduk.sh
export PORECHOP=$BENCHMARK_BIN/porechop_abi
export BARBELL=$BENCHMARK_BIN/barbell
export SAMTOOLS=$BENCHMARK_BIN/samtools
export MINIMAP2=$BENCHMARK_BIN/minimap2
# dorado, where it is installed, is tools/dorado-2.1.2-linux-x64/bin
