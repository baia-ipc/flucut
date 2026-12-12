# JSON summary

flucut always writes a machine-readable summary of the run to
`outdir/flucut_summary.json`, with the same information as the HTML
report (`outdir/flucut_report.html`) and the dashboard
(`outdir/flucut_dashboard.html`). The file is written to a temporary
file and then renamed, so that it can be read at any time.

## Format (version 1)

Top level:

| key | type | description |
|---|---|---|
| `format` | integer | version of this format (1) |
| `program`, `version` | string | `"flucut"` and its version |
| `updated` | string | time of writing (ISO 8601) |
| `running` | boolean | `true` while the run is in progress (the summary is rewritten after each group of input files, in the live mode after each file); `false` in the summary of the end of the run |
| `command` | string | the command line |
| `scheme` | object | the primer scheme: `name`, the names of the primers of the `left` and `right` ends of an amplicon, arrays of strings, in the order of the scheme, and `choice` (see below) |
| `trim_policy` | string | `"primer"` (no references) or `"terminus"` (with `-r`: conserved termini kept at terminal ends) |
| `references` | object or null | with `-r`: `file` (the path given), `sequences` (array of `name`, `length`, `virus` (`"A"` or `"B"`, from the FASTA description), `segment` (1-8, from the description and read in the numbering of that type, see the manual) and `gene` (e.g. `HA`), `null` if the description names no segment); `null` without references |
| `settings` | object | the options, see below |
| `length_bin` | integer | width of the bins of the length histograms (10 bases) |
| `length_max` | integer | the last bin of a histogram contains all lengths from this value on (4000) |
| `short_fraction` | number | a complete amplicon is short if shorter than this fraction of its reference (0.9) |
| `min_depth` | integer | the depth from which a position is well covered (50) |
| `complete_fraction` | number | a segment is complete if at least this fraction of its positions is well covered (0.9) |
| `second_subtype_min_excess`, `second_subtype_min_share` | number | the reads of a second HA or NA subtype are above the threshold if they exceed those expected by chance by at least this number of reads (2.5: 3 reads where none is expected) and by at least this fraction (0.01) of the reads counted (see `subtype_reads` below) |
| `all` | section | statistics of all reads |
| `groups` | array | for each group of input files (a file given directly, a directory, or each barcode directory of a `fastq_pass` directory): `name`, `files` (number of input files), `processed` (`false`: not processed yet, then no further keys), and the keys of a section |

The choice of the scheme (`scheme.choice`): `null` when the scheme was
given with `-s`; with `-s auto`, an object:

| key | type | description |
|---|---|---|
| `mode` | string | `"auto"` |
| `outcome` | string or null | `"chosen"` (the scheme whose tails were found), `"untailed"` (no tail at either end), `"ambiguous"` (two tails at an end), `"not_found"` (too few read ends with a conserved terminus) or `"no_scheme"` (no built-in scheme has the tails found); in all but the first the default scheme was used. `null` until the first input file is read |
| `influenza_a_scheme` | string | the scheme of influenza A used (to which `ibv-ga2` is added when the run may hold influenza B) |
| `reads`, `file` | integer, string | the reads counted, at the start of this file |
| `left`, `right` | object | for each end: `state` (`"tailed"`, `"untailed"`, `"ambiguous"` or `"few"`), `read_ends_with_terminus` (the read ends at which the conserved terminus was found) and `tails` (for each tail of the built-in schemes of influenza A at that end, the read ends at which it was found directly in front of the terminus) |

Settings:

| key | type | description |
|---|---|---|
| `max_errors` | object | the errors allowed in a primer (`-e`): `mode` (`"fixed"`), `value` (below 1: a fraction of the length of the primer, otherwise a number of bases) |
| `platform` | string | the platform used: `"nanopore"` or `"illumina"` (given with `-p`, or read from the reads with `-p auto`) |
| `platform_check` | object | the lengths of the first reads against the platform (see below) |
| `window` | integer | `-w`: a primer must lie within this many bases of its end of the read |
| `min_length` | integer | `-m`: shorter reads after the trimming are not written |
| `probe_length`, `probe_errors`, `terminal_window`, `exhaustive_search` | integer, number, integer, boolean | the options of the classification against the references (used only with `-r`) |
| `segment` | integer or null | `--segment`: the segment (1-8) whose references alone were used for the classification; `null`: all segments |
| `report_segment` | integer or null | `--report-segment` (or `--segment`): the segment (1-8) shown in the per-reference parts of the HTML report; `null`: all. The JSON summary itself always describes all the references |
| `tags` | boolean | the tags are appended to the titles of the reads (`false`: `--no-tags`) |
| `chimeras` | string | `--chimeras`: what is written of the reads which contain several amplicons: `keep`, `cut` or `filter` |
| `deletions` | string | `--deletions`: what is written of the reads with an internal deletion: `keep`, `cut` (two records, the two flanks, cut at the junction) or `filter` |
| `unplaced` | string | `--unplaced`: what is written of the reads the references place on no segment: `keep` (all), `filter` (none), `filter-amplicon` (all but the unplaced amplicons) or `filter-fragment` (all but the unplaced fragments) |
| `by_category` | boolean | `--by-category`: the reads of each input are written to seven files, one for each category of reads (see `written_by_category`) |
| `threads` | integer | `-j` |
| `compress_level` | integer | `--compress-level`: the gzip compression level of the outputs |

The platform check (`settings.platform_check`; how it decides: the
manual, *How it works*, *The platform*):

| key | type | description |
|---|---|---|
| `given` | string | `-p`: `"auto"`, `"nanopore"` or `"illumina"` |
| `stop_if_contradicted` | boolean | a platform given, checked: flucut stops if the reads are clearly of the other one (`false` with `-p auto` or `--no-platform-check`) |
| `reads_look` | string or null | what the lengths of the first reads say: `"illumina"`, `"nanopore"`, `"likely_illumina"`, `"likely_nanopore"` or `"too_few_reads"`; `null` while not read yet (live mode) |
| `mismatch` | boolean | the reads look like the other platform than the one used, clearly or weakly: the HTML report shows a warning |
| `reads` | integer or null | the reads looked at (at most 1000, at the start of `file`) |
| `longest` | integer or null | the length of the longest of them |
| `share_at_longest` | number or null | the share of them within one base of the longest (reads of a fixed length: Illumina) |
| `share_long_reads` | number or null | the share of them longer than 600 bases (longer than any Illumina read: nanopore) |
| `file` | string or null | the file looked at: the first file of the first input |

Section (statistics of a set of reads):

| key | type | description |
|---|---|---|
| `reads` | object | `in`, `bases_in` (reads read and their bases), `written`, `bases_written`, `both_primers`, `one_primer`, `no_primer` (reads by number of ends at which a primer was found), `dimers` (both primers and nothing between them), `too_short` (not written: empty or shorter than `-m` after the trimming; dimers included), `filtered` (not written: filtered out by `--deletions filter`, `--unplaced filter*` or `--chimeras filter`), `minus_strand` (reads whose primers were found on their reverse complement), `with_internal_match` (reads with primer matches inside them), `split` (reads split into several amplicons: `in` and `bases_in` count the reads of the input, the other counts each part as a read), `cut_at_junction` (reads with an internal deletion cut at their junction, `--deletions cut`: `written`, `bases_written`, `too_short` and `written_by_category` count each flank as a read), `cut_again` (of those, the reads cut again at a short deletion next to the junction; each piece counts as a read), `adapter_start`, `adapter_end` (reads with a Nanopore adapter removed at their start, at their end: searched only at the ends without a primer, `--adapters`) |
| `read_lengths` | object | for the reads of the `input` and for the reads `written`: `reads`, `bases`, `min`, `max`, `mean`, `median` and `n50` (the length such that half of the bases are in reads at least that long); the median and the N50 are exact to 20 bases |
| `read_quality` | object | for `input` and `written`: `reads` (those with qualities), `median` (of the qualities of the reads, to 1 unit) and `q10`, `q20` (the fractions of the reads with a quality of at least 10, 20); the quality of a read is the Phred score of the mean error probability of its bases; `null` for reads without qualities |
| `sequencing` | object | what the titles of the reads say about the run: `flow_cell`, `run`, `basecall_model`, `sample`, `experiment` (the fields of MinKNOW), `instrument` (Illumina) and `start_time` (the earliest among the titles read); each a string, `"several"` if the reads differ, or `null` if not known. The title of one read in a thousand is read |
| `sample` | object or null | with references, the sample itself: `state` (`complete`: all segments expected are complete; `partial`; `incomplete`: some are missing; `few_reads`, `not_located`: not complete, and it cannot be judged, with fewer than 1000 reads or half or more of the read ends not located), `virus` (`"A"` or `"B"`: the type of the references its reads were located in), `subtype` (string or null: the subtype for influenza A, e.g. `"H5N1"`, and `"B"` with its lineage where a reference names one, e.g. `"B/Victoria"`, for influenza B), `segments_expected`, `segments_found`, `segments_complete`, `ends_not_located` (fraction), `reads_placed` (fraction of the reads, after splitting, placed on a segment of the references), `subtype_reads` (the reads of each HA and NA subtype, see below), `flags` (what deserves attention: `few_reads`, `no_primer`, `not_located`, `few_reads_placed` (fewer than 30% of the reads placed on a segment), `internal_priming`, `internal_deletions`, `cleavage_site`, `markers`, `second_ha_subtype`, `second_na_subtype`, `distant_ha_reference`, `distant_na_reference`) and `segments`: for each segment expected, `segment` (its number in the type of the sample: influenza B numbers PB1 1 and PB2 2), `gene`, `state` (`missing`, `low`, `partial`, `complete`) and, if found, `reference` (the reference whose positions the row uses: the one chosen for the segment in most input files, then the one with most complete amplicons), `references_summed` (the number of references of the segment, of the row's subtype in the HA and the NA, whose reads the row sums), `length`, `mean_depth`, `median_depth`, `median_terminal_5p_depth` (the median depth counting only the 5' terminal reads, the reads whose amplicon started at a segment end and was not internally primed at its 3' end), `covered` and `well_covered` (fractions of the positions with a read, with at least `min_depth` reads), `internal_5p` (fraction of the depth from reads internally primed at the 5' end), `internal_3p` (... at the 3' end only), `deletion` and `minus_strand` (fractions of the depth), `complete_amplicons`, `short_complete`. Depths are estimated from the positions of the reads, not from a mapping. `null` without references |
| `cleavage_site` | object or null | with references and an HA reference containing the fusion peptide: the cleavage site of the haemagglutinin as the reads carry it (see `docs/manual/cleavage_site.rst`): `chemistry` (`"Illumina"`, `"R10"`, `"R9"` or `"unknown"`), `reads_searched`, `reads` (the reads the site was read from), `distinct_motifs` and `distinct_sites` (the distinct spellings and the distinct residues among those reads, the readings of single misread reads included, so large in nearly every sample), `supported_sites` (the residues carried by at least 10% of the reads and at least 2 reads: the sites the sample holds), `motif` (the 24 bases, the most frequent spelling) and `protein` (the 8 residues), `motif_reads`, `support` (fraction of `reads` carrying those residues), `multibasic_share` (fraction of the reads whose own site is multibasic), `basic_residues`, `control_reads` and `control_support` (the same reads in two windows beside the site, where the sequence is ordinary), `reads_disagree_beside_the_site`, `fusion_peptide` with `fusion_peptide_reads` and `fusion_peptide_support` (the anchor as the reads carry it) and `reference_fusion_peptide`, `reads_as` (`multibasic`, `monobasic` or `unreadable`), `reference_site` (the site of the HA reference of the sample) and `disagrees_with_reference`, `verdict` (`firm`, `confirm` or `too few reads`), `listed_motif` (the motif over the 20 residues before the fusion peptide, compared with the list of OFFLU, see `docs/manual/cleavage_site.rst`: `status` (`listed_high`, `listed_low`, `listed_both`, `not_listed`, `not_read`, `not_applicable`), `residues` (the most frequent 20 residues, `null` if no read carries them all), `reads` (the reads carrying all 20) and `support` (the share of them carrying those residues), `basic_run` (the basic residues before the cleavage) and `listed_as`: the listed motif the residues end with, `motif`, `subtype`, `rows` (the rows of the list carrying it) and `entries`: one object for each row, with `subtype`, `phenotype` (`LP`, `HP` or `LP/HP`), `table` and `source` (the virus or clade the row is for); `null` if not listed), and `sites`: the most frequent sites in the same reads, each `protein`, `motif`, `reads`, `share` and `reads_as`. `null` where the site was not read |
| `markers` | array | with references: what the reads carry at each marker of the table (see `docs/manual/markers.rst`), one object per marker the reads were searched for, in the order of the table; an empty array where none was (no references, or no anchor in them). Each: `name` (e.g. `"PB2-627"`), `protein`, `segment` (1-8), `positions` and `numbering` (the published positions and the convention they are counted in), `meaning`, `reads_searched`, `reads` (the reads a value was read from), `distinct_values` (the distinct values among them, the values of single misread reads included), `supported_values` (the values carried by at least a tenth of the reads and at least 3 reads: the values the sample holds, more than one of them a mixture), `value` (the most frequent, `null` where no read gave one) with `value_reads` and `support` (its share of `reads`), `reference_value` (what the reference of the sample carries, `null` where it is not known) and `differs_from_reference`, `anchor_reads` and `anchor_support` (the same reads where the anchor matched, which is how much they agree where nothing is difficult) with `reads_disagree_at_the_anchor`, `anchor_residues` (the residues the reads carry where the anchor matched, most frequent), `reference_anchor_residues` (those of the reference) and `anchor_differs_from_reference` (they differ: a strain difference where it is one residue, an anchor which matched somewhere else where it is more), `attention` and `attention_share` (a value the sample holds is one worth a look, and the share of the reads carrying such a value), `verdict` (`firm`, `confirm`, `unresolved` or `too few reads`), and `values`: the most frequent values in the same reads, each `value`, `reads`, `share` and `attention` |
| `primers` | object | for each end (`left`, `right`): the reads in which each primer of the scheme was found at that end, by primer name |
| `written_by_category` | object or null | with references: the reads written, by category (the `ct` tag): `terminal_5p` (5' terminal reads: the 5' end at a segment terminus, the 3' end not internally primed; the read may end before its 3' end), `internal_5p` (internally primed at the 5' end, whatever the 3' end), `internal_3p` (internally primed at the 3' end, the 5' end not), `deletion` (internal deletions, whatever the ends), `fragment` (placed on a segment, no 5' primer), `unplaced_amplicon` (a complete amplicon of the length of a segment the references place on no segment), `unplaced_fragment` (another read the references place on no segment); their sum is `reads.written`; `null` without references. The manual (*Output*, *Reads by category*) gives the order in which a category is chosen |
| `filtered_by_category` | object or null | with references: the reads filtered out (not written), by the same categories; their sum is `reads.filtered`; `null` without references |
| `ends` | object or null | with references: for each end (`left`, the 5' end; `right`, the 3' end), the ends with a primer of that end by origin: `terminal`, `internal`, `unknown` (not located in the references); and `right_left_primer`, the right ends with a primer of the left end facing the layout instead (the `ff` tag: a Uni12-side primer that primed the 3' end), by origin; `null` without references |
| `internal_sites` | array or null | with references: the internal priming sites, by decreasing number of reads (at most 1000): `reference`, `end` (`left`, the 5' end, or `right`, the 3' end, whichever primer primed it), `primer` (the name of the primer of the scheme which primed the site: a primer of that end, or, at the `right` end, a primer of the left end facing the layout, the `ff` tag; a place primed by two primers is two sites, each with its own `reads`), `position` (1-based position on the plus strand of the reference of the first base after the primer, as in the `ml`/`mr`/`mf` tags of the reads, where most read ends of the site mapped), `from`, `to` (the range of the positions of the site: positions at most 5 bases apart are one site), `reads`; `null` without references |
| `short_complete` | integer or null | with references: the complete amplicons shorter than 90% of their reference (as in `summary.tsv`); `null` without references |
| `complete_amplicons` | array | the complete amplicons (reads with the primers of both ends) of each group of the lengths with at least one amplicon: `group` (the reference to which the bases after the left primer, or else the right primer, mapped; `not_located`; or `all` without references), `reference_length` (`null` if not a reference), `amplicons`, `main_length` (start of the most frequent bin), `short` (amplicons shorter than 90% of the reference; `null` if not a reference), `short_main_length` (start of the most frequent bin of the short amplicons; `null` if none), `histogram` (the counts of the bins of the length between the primers, from 0, up to the last non-empty bin) |
| `coverage` | array or null | with references: for each reference with located reads, the coverage by read origin, as drawn in the report: `reference`, `length`, `positions` (up to 200 positions, 0-based, evenly spaced along the reference) and `depth`, with the depth at those positions of each class of reads with reads on the reference: `terminal_plus`, `terminal_minus` (5' terminal reads, by strand), `internal_5p_plus`, `internal_5p_minus` (internally primed at the 5' end), `internal_3p_plus`, `internal_3p_minus` (at the 3' end only), `no_primer`, `not_located` (the two kinds of other reads) and `deletion` (internal deletions). It is estimated from the positions of the reads, not from a mapping, and counts the bases of the reads as written: at a terminal end whose conserved terminus is kept (12 bases at the 5' end and 13 at the 3' end in influenza A, 9 and 10 in influenza B) the depth reaches the end of the segment; `null` without references |

Reads of each HA and NA subtype (`sample.subtype_reads`): an object with
the keys `ha` and `na`, each an object or `null`; `null` as a whole
where nothing was counted (influenza B, references without subtypes or
with one reference per segment, and `all` in a run of several samples,
whose subtypes may differ). The counts are those of the reads from
which the references of the sample were chosen: the first 2000 reads of
its first file (up to 20,000 if a segment has too few probes located
in them).

| key | type | description |
|---|---|---|
| `leading` | string | the subtype with most probes located in its references, e.g. `"H5"` (`"N1"` for the NA) |
| `second` | string or null | the other subtype whose reads exceed most those expected by chance; `null` if no read is of another subtype |
| `reads` | integer | the reads with several voting probes in the gene (a probe votes if it is located in the references and no reference of another subtype matches it as well) |
| `leading_reads`, `second_reads` | integer | of them, the reads whose probes all vote for the leading subtype, for the second one |
| `second_expected` | number | the reads expected to be all for the second subtype if each probe voted independently of its read (a read with *k* voting probes is all for a subtype with the fraction *p* of the votes with probability *p*^*k*) |
| `second_excess` | number | `second_reads` minus `second_expected` |
| `second_share` | number | `second_excess` as a fraction of `reads` |
| `above_threshold` | boolean | `second_excess` is at least `second_subtype_min_excess` and `second_share` at least `second_subtype_min_share`; the sample then has the flag `second_ha_subtype` or `second_na_subtype` |
| `scattered_reads` | integer | of `reads`, those whose probes agree on no subtype |
| `scattered_share` | number | `scattered_reads` as a fraction of `reads` |
| `distant_reference` | boolean | `scattered_share` is at least 0.5 with at least 20 reads counted: the reads of the segment fit no reference of the set, and the subtype of that segment rests on few reads. The sample then has the flag `distant_ha_reference` or `distant_na_reference` |

Reads of a second subtype can come from a mixed infection, from a
contamination of the sample, or from barcode crosstalk between the
samples of a run; the summary says what was observed, not which of them
it is. Two viruses of one subtype are not told apart, and the other six
segments are not looked at.

Scattered reads tell the two cases apart: a second virus gives reads
which agree among themselves on another subtype, a segment with no
close reference gives reads which agree on nothing, because the probes
of one read then match here one subtype and there another.

For example, the internal priming sites of each group with `jq`:

    jq -r '.groups[] | .name as $g | .internal_sites[]? |
           [$g, .reference, .end, .primer, .position, .reads] | @tsv' \
        out/flucut_summary.json

The state, the subtype and the segments at a depth of 50 or more of
each sample:

    jq -r '.groups[] | [.name, .sample.state, .sample.subtype,
           (.sample.segments | map(.well_covered // 0 | . * 100 | floor)
            | join(" "))] | @tsv' out/flucut_summary.json

The samples with reads of a second HA subtype above the threshold:

    jq -r '.groups[] | select(.sample.subtype_reads.ha.above_threshold)
           | [.name, .sample.subtype_reads.ha.leading,
              .sample.subtype_reads.ha.second,
              .sample.subtype_reads.ha.second_reads,
              .sample.subtype_reads.ha.reads] | @tsv' \
        out/flucut_summary.json

The samples whose reads carry a residue worth a look, with the marker,
the value and the share of the reads carrying it:

    jq -r '.groups[] | .name as $g | .markers[]? | select(.attention)
           | [$g, .name, .value, .attention_share, .reads, .verdict]
           | @tsv' out/flucut_summary.json
