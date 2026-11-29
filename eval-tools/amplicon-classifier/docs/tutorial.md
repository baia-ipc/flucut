# Tutorial

## One sample

You have the reads of a sample as the sequencer wrote them:

    run1/barcode01.fastq.gz

Run:

    ./amplicon-classifier -v -j 16 -o classifier/barcode01 \
        run1/barcode01.fastq.gz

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
      ./amplicon-classifier -j 32 -o classifier/$name $fq
    done

The overview of several samples is made by `predictions-eval-overview`,
from the comparisons with flucut.

## Your own references

By default the references are the set which flucut downloads
(`~/.cache/flucut/flu-a-references-v3.fasta`); run flucut once to get
it, or give a FASTA file of complete segments with `-r`. As in flucut,
the segment of a record is read from its description (`segment 4`); from
several records of a segment the closest to the sample is used. Records
without a segment number are all used.
