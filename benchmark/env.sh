# The programs of the benchmark, as the scripts of code/benchmark expect
# them (source this file). Each entry of bin/ is the program itself or a
# two-line launcher of the installed one.
run_dir=/home/baia/prj/flucut/processed
export PATH=$run_dir/bin:$PATH        # python3 (with edlib), cutadapt
export FLUCUT=$run_dir/bin/flucut
export IRMA=$run_dir/bin/irma
export IRMA_CORE=$run_dir/bin/irma-core
export BBDUK=$run_dir/bin/bbduk.sh
export PORECHOP=$run_dir/bin/porechop_abi
export BARBELL=$run_dir/bin/barbell
export SAMTOOLS=$run_dir/bin/samtools
export MINIMAP2=$run_dir/bin/minimap2
# dorado is not installed on this machine: DORADO stays unset
