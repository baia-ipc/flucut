# Time and memory: `measure.py`

    MEASURE_CPUS=28-31 python3 -I benchmark/scoring/measure.py flucut \
        "flucut -j 4 -o out reads.fastq.gz"

It reports the wall time, the CPU time and the peak memory of a
command; with `MEASURE_CPUS=<list>` in the environment the command is
confined to these processors (e.g. 4 cores of a larger machine). It
also reports how quiet the machine was: the load average when the
command started, and the CPU time other programs spent on the
processors of `MEASURE_CPUS` meanwhile (close to 0 when nothing
disturbed the measurement).
