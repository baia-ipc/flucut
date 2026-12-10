# Running flucut and IRMA

How flucut and IRMA were run on the 2026_GAIA_GAKA samples
(19–20 November 2026), with the paths, options and versions needed to
run them the same way. Everything runs on this workstation (64 cores) as
plain commands: no conda environment and no environment module is
loaded for either tool.

## Locations

| What | Path |
|---|---|
| flucut source (git checkout) | `/home/baia/prj/flucut/code` |
| flucut binary | `/home/baia/prj/flucut/code/bin/flucut` |
| IRMA | `/home/virology/users/jurre/software/irma-v1.4.0/flu-amd/IRMA` |
| Raw reads | `/home/virology/users/jurre/2026_GAIA_GAKA/<sample>[_done]/<sample>.fastq.gz` |
| flucut output | `/home/baia/prj/flucut/2026_GAIA_GAKA/` |
| IRMA output | `/home/baia/prj/flucut/2026_GAIA_GAKA_irma/` |

Some raw read directories carry a `_done` suffix; the fastq file inside
never does.

## Versions

- **flucut 0.1**, git commit `c24f4b4`
  (`c24f4b41dee324d21fa7fc533ee2b8cc9c8dd272`, the head of the checkout
  when the reads were trimmed). Whether the working tree had
  uncommitted changes at that moment is not recorded.
  The binary now in `code/bin/` is newer: built on 23 November from
  commit `18dde1d` plus uncommitted changes. To trim with the same code
  as the 2026_GAIA_GAKA run, build commit `c24f4b4` (see below).
- **IRMA 1.4.0** (irma-core-cli 0.11.0), module `FLU-minion`
  (parameter file "FLU MinION" 1.0).
- Build tools: gcc 13.3.0 and make. IRMA uses `/usr/bin/R` and the
  `perl` found first in `PATH`
  (`/home/baia/users/giorgio/software/mambaforge/bin/perl`, the base
  mambaforge installation).

## flucut

Build (only a C compiler and `make` are needed):

```bash
cd /home/baia/prj/flucut/code
make
bin/flucut --version    # flucut 0.1
```

To build commit `c24f4b4` without touching the checkout:

```bash
git -C /home/baia/prj/flucut/code worktree add /path/to/flucut-c24f4b4 c24f4b4
make -C /path/to/flucut-c24f4b4
```

Command, run from `/home/baia/prj/flucut/code`, all ten samples in one
call:

```bash
OUT=/home/baia/prj/flucut/2026_GAIA_GAKA
RAW=/home/virology/users/jurre/2026_GAIA_GAKA
/usr/bin/time -v bin/flucut -j 32 -o $OUT -L $OUT/flucut.log \
  $RAW/20240804_Influenza_Run_25_R10_barcode01/20240804_Influenza_Run_25_R10_barcode01.fastq.gz \
  $RAW/20240814_Influenza_Run_26_R10_barcode04/20240814_Influenza_Run_26_R10_barcode04.fastq.gz \
  $RAW/20250204_Influenza_Run_02_R10_barcode01_done/20250204_Influenza_Run_02_R10_barcode01.fastq.gz \
  $RAW/20250528_Influenza_Run_12_R10_barcode01/20250528_Influenza_Run_12_R10_barcode01.fastq.gz \
  $RAW/20250528_Influenza_Run_12_R10_barcode02/20250528_Influenza_Run_12_R10_barcode02.fastq.gz \
  $RAW/20250617_Influenza_Run_18_R10_barcode07/20250617_Influenza_Run_18_R10_barcode07.fastq.gz \
  $RAW/20250617_Influenza_Run_18_R10_barcode37/20250617_Influenza_Run_18_R10_barcode37.fastq.gz \
  $RAW/20250621_Influenza_Run_19_R10_barcode10_done/20250621_Influenza_Run_19_R10_barcode10.fastq.gz \
  $RAW/20250709_Influenza_Run_26_R10_barcode01_done/20250709_Influenza_Run_26_R10_barcode01.fastq.gz \
  $RAW/20250709_Influenza_Run_26_R10_barcode02_done/20250709_Influenza_Run_26_R10_barcode02.fastq.gz \
  > $OUT/run.stdout 2> $OUT/run.stderr
```

Options: `-j 32` threads, `-o` output directory, `-L` log file. Nothing
else was set, so every other setting was the default of that commit, as
recorded in `flucut_summary.json`:

- primer scheme `uni12-mbt13` (left `uni12r`, right `mbtuni-13`), trim
  policy `terminus`
- platform `nanopore`; `max_errors` auto (0.2, from an error rate of
  0.0145 estimated on 1000 reads of the first file)
- window 100, minimum length 1, probe length 32, probe errors 0.2,
  terminal window 60, exhaustive search off
- tags on, splitting on, compression level 6

Output in `$OUT`: one `<sample>.fastq.gz` per input, `flucut.log`,
`flucut_report.html`, `flucut_summary.json` (holds the full command and
settings), `summary.tsv`, `lengths.tsv`. Wall time 7 min 18 s, peak
memory 0.57 GB.

## IRMA

IRMA is run once per sample with the script
`/home/baia/prj/flucut/2026_GAIA_GAKA_irma/run.sh`:

```bash
cd /home/baia/prj/flucut/2026_GAIA_GAKA_irma
./run.sh 20240804_Influenza_Run_25_R10_barcode01 20250528_Influenza_Run_12_R10_barcode01 ...
```

For each sample the script runs:

```bash
IRMA=/home/virology/users/jurre/software/irma-v1.4.0/flu-amd/IRMA
export TMPDIR=/dev/shm
/usr/bin/time -f "$sample %e s" "$IRMA" FLU-minion \
  "../2026_GAIA_GAKA/$sample.fastq.gz" "${sample}_flucut_IRMA" \
  --external-config irma_config.sh > "$sample.log" 2>&1
```

- Module: `FLU-minion`.
- Input: the reads written by flucut (single fastq, not paired).
- Output: `<sample>_flucut_IRMA/` and `<sample>.log` next to the script.
- `irma_config.sh` contains one line, `TMP=/dev/shm`: IRMA's working
  files go to shared memory because the largest samples need more space
  than `/tmp` offers. No assembly parameter is changed.

The effective parameters of each run are in
`<sample>_flucut_IRMA/logs/run_info.txt`; apart from the sample name,
input and working directory they are identical in all eleven runs.

Two details of the existing runs:

- Four samples (`20240814_…_barcode04`, `20250617_…_barcode37`,
  `20250621_…_barcode10`, `20250709_…_Run_26_…_barcode01`) were run
  with the working directory in `/tmp` (IRMA's default) instead of
  `/dev/shm`. Module and parameters are the same.
- One sample was also run on the untrimmed reads, as a comparison:
  output `20250617_Influenza_Run_18_R10_barcode07_IRMA/`, log
  `20250617_Influenza_Run_18_R10_barcode07_raw_reads.log`. Its command
  line was not saved; from `run_info.txt` it corresponds to:

  ```bash
  cd /home/baia/prj/flucut/2026_GAIA_GAKA_irma
  TMPDIR=/dev/shm $IRMA FLU-minion \
    /home/virology/users/jurre/2026_GAIA_GAKA/20250617_Influenza_Run_18_R10_barcode07/20250617_Influenza_Run_18_R10_barcode07.fastq.gz \
    20250617_Influenza_Run_18_R10_barcode07_IRMA \
    --external-config irma_config.sh \
    > 20250617_Influenza_Run_18_R10_barcode07_raw_reads.log 2>&1
  ```

For the other nine samples, IRMA runs on the raw reads made by the
virology group are in
`/home/virology/users/jurre/2026_GAIA_GAKA/<sample>[_done]/<sample>_IRMA/`
(`20250617_…_barcode07` has none there). How those were run is not
documented here.

Run time: see the last line of each `<sample>.log` (seconds, from
`/usr/bin/time`).

## How this project runs them

sample-runner reads the dataset file and runs the samples the way
described above, with these differences.

- **flucut is a build of its own**, not the binary in `code/bin/`. It is
  exported from the repository with `git archive` and built with `make`
  (gcc 13.3.0); `tools:` in the dataset file names the build, and every
  `flucut_summary.json` names it again in its command line. The post-hoc
  tool comes from the same commit and runs with the conda environment
  `flucut-posthoc` (`~/software/mambaforge/envs/flucut-posthoc`).

  ```bash
  git -C /home/baia/prj/flucut/code archive <commit> | tar -x -C <build dir>
  make -C <build dir>
  ```

- **flucut is run once per sample** with the default settings of that
  commit: one output file of trimmed reads, which IRMA and the post-hoc
  analysis read (no `--by-category`; the counts of the read classes are
  in `flucut_summary.json` all the same). Defaults that differ from commit `c24f4b4`: minimum read length 50
  (was 1), and the reads ends are classified with the built-in
  references (`~/.cache/flucut/flu-a-references-v1.fasta`), keeping the
  conserved termini at terminal ends and removing the whole primer at
  internal ends.

  ```bash
  .tools/flucut-21ed02a/bin/flucut -j 8 \
    -o results/RUN/barcodeNN/flucut -L results/RUN/barcodeNN/flucut/flucut.log \
    results/RUN/barcodeNN/reads/RUN_barcodeNN.fastq.gz
  ```

- **flucut reports: commit `82e65ad`**
  (`82e65ad662ac6a1dc79e0c30afa36dd4ee93f443`), exported and built the
  same way into `.tools/flucut-82e65ad/`. Its trimming is the same as
  that of `21ed02a`; its reports add numbers such as the median depth of
  the 5' terminal reads of each segment. The stored flucut output of each
  sample was written with it (same command as above), kept only where the
  trimmed reads and read counts were the same as those of `21ed02a`; the
  run reports (`flucut-batches`) use it too. IRMA was not run again.

- **post-hoc reports: commit `deeeff5`** (foldable sections), only its
  `posthoc/` folder exported into `.tools/flucut-deeeff5/`. Each stored
  `posthoc_report.html` was rendered from its `posthoc_summary.json`
  (`flucut-posthoc-overview --reports`); the post-hoc code of `21ed02a`
  wrote those summaries, and nothing was mapped again.

- **IRMA** is the same installation, module and `irma_config.sh`
  (copied to `workflow/config/irma_config.sh`). Each run gets
  `NSLOTS=6` (8 for the four pilot samples), which caps the processes
  IRMA starts (by default it takes all 64 cores) so that ten runs share
  the machine; the assembly
  parameters do not change. The nine baselines rerun here are compared
  with Jurre's runs of the same reads in the report.

- **Raw reads** of a sample are the files of `fastq_pass/barcodeNN`
  joined in batch order; for the ten earlier samples the result has
  exactly the size of Jurre's `<sample>.fastq.gz`. Runs not
  demultiplexed on the instrument use the per-barcode files written by
  Porechop (see the manifest in the dataset folder, column `reads_source`).

- **Python** for the manifest, the site analysis and the report: conda
  environment `.conda/analysis` from `workflow/envs/analysis.yml`.


