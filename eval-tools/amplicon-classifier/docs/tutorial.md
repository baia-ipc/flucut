# Tutorial

## One sample

You have the reads of a sample as the sequencer wrote them:

    run1/barcode01.fastq.gz

Choose the references, then classify:

    ./choose-references -j 16 -o refs/barcode01.fasta \
        run1/barcode01.fastq.gz
    ./amplicon-classifier -v -j 16 -r refs/barcode01.fasta \
        -o classifier/barcode01 run1/barcode01.fastq.gz

`-v` reports the progress; the sample is named after the reads file
(`barcode01`), or name it with `-n`.

Open `classifier/barcode01/classifier_report.html` and read it from the
top:

1. **Badges and tiles**: the segments complete, what deserves attention
   (amplicons of another template, internal priming, internal
   deletions), the subtype of the mapping, the main numbers.
2. **Reads**: what the reads are (influenza, other amplicons, not
   mapped, primer dimers), the amplicons by origin, the primers found.
3. **Internal priming sites**: the largest sites.
4. **Segments**: one strip per segment with the coverage by read origin
   and the lengths of the complete amplicons.
5. **All numbers**: open a table when you need the exact counts.

To compare flucut with this classification, or IRMA runs before and
after flucut, run the other packages on the output directory:

    ../predictions-eval/predictions-eval -c classifier/barcode01 \
        -o predictions/barcode01 -f trimmed/barcode01.fastq.gz \
        -s trimmed/flucut_summary.json
    ../irma-before-after/irma-before-after compare -c classifier/barcode01 \
        -o irma/barcode01 -b irma_runs/barcode01_IRMA \
        -a irma_runs/barcode01_flucut_IRMA

## A whole run

Each sample in its own directory:

    for fq in run1/*.fastq.gz; do
      name=$(basename $fq .fastq.gz)
      ./choose-references -j 32 -o refs/$name.fasta $fq
      ./amplicon-classifier -j 32 -r refs/$name.fasta \
          --alignments alignments/$name -o classifier/$name $fq
    done

The overview of several samples is made by `predictions-eval-overview`,
from the comparisons with flucut.

## Your own references

amplicon-classifier maps the reads to the references given with `-r`,
whatever they are: complete segments, one per segment (a record without
the conserved terminus counts from its own first or last base). To
choose them from a set of your own:

    ./choose-references -r my_set.fasta -o refs/barcode01.fasta \
        run1/barcode01.fastq.gz

As in flucut, the segment of a record is read from its description
(`segment 4`); from several records of a segment the closest to the
sample is chosen. Records without a segment number are all kept. By
default the set is flucut's current built-in set, as flucut caches it
(run flucut once to get it).
