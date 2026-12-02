# Public runs

`run-real-nanopore.sh` and `run-real-illumina.sh` take a run accession
of SRA, the accessions of the eight segments of its isolate in GenBank,
an output directory and, optionally, a directory for the downloads:

    benchmark/public_runs/run-real-nanopore.sh SRR36760543 \
        PZ239631.1,PZ239632.1,PZ239633.1,PZ239634.1,PZ239635.1,PZ239636.1,PZ239637.1,PZ239638.1 \
        work/SRR36760543 reads/SRR36760543

They download the reads (ENA) and the segments (NCBI), trim the reads
with each tool (timed), map them to the segments of the isolate and
count the codon of the internal priming site by where the reads start
(`site-codon` of eval-tools/amplicon-classifier), and assemble the reads
of each tool with IRMA; the consensus sequences are compared with that of the untrimmed reads.
flucut is run with its default options, with `-r off` and with the
segments of the isolate as references; for the Nanopore runs also
with the file given in `REFERENCES` (complete segments, with the
untranslated regions, which most GenBank records lack). `IRMA_JOBS`
sets how many assemblies run at a time.

`read_origins.py` writes, from the JSON summaries of flucut runs, the
table of the 5' read ends by origin (terminal, internal, not located)
and the largest internal priming sites:

    python3 -I benchmark/public_runs/read_origins.py \
        SRR36760543=work/SRR36760543/flucut/flucut_summary.json

## How the runs were chosen

The Illumina run SRR34913296 comes from a scan of the H5N1 HA records
of GenBank (query `"Influenza A virus"[Organism] AND H5N1 AND (segment
4 OR hemagglutinin) AND 1600:2000[SLEN]`) for records with AAA (Lys)
rather than ATA (Ile) at the codon of the Uni12-like site (GLFGAKAG),
and for those that link to SRA runs. The runs found are from the USDA
surveillance of H5N1 in dairy cattle (PRJNA1102327; Illumina NextSeq
2000, paired, 148 bases). The scan is described in the methods
(`docs/methods/methods.md`, SCAN_RECORDS); its counts are in
`manuscript-preparatory-work/study-result-summaries/public_data_and_database_scan.md`.
