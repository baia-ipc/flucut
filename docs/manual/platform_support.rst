Platform and virus support
==========================

flucut's nanopore path is the primary supported workflow. **Illumina is
not fully supported**: paired fragments can be trimmed, but without
placement most read categories, segment-specific marker interpretation,
and deletion-junction analysis are unavailable or behave differently.
The read
categories are ``full``, ``internal_5p``, ``internal_3p``, ``deletion``,
``fragment``, ``unplaced_amplicon`` and ``unplaced_fragment``; the last
two are the complete amplicons of the length of a segment which the
references place on no segment, and all other reads placed on no
segment (:ref:`reads-by-category`).
The table is written by ``write_support_table.py`` from the records of
``platform_support.yaml``, both in the folder ``platform_support_table/``
next to the repository.

.. MATRIX START
.. list-table::
   :header-rows: 1
   :widths: 14 22 22 22 22

   * - Capability
     - Nanopore / influenza A
     - Nanopore / influenza B
     - Illumina / influenza A
     - Illumina / influenza B
   * - Detection and defaults
     - supported and measured: -p auto works for A (104 in-house; 83 public; simulations)
     - supported and measured: -p auto is virus-independent (real and simulated runs)
     - supported and measured: -p auto; 12 runs, 15.25 M reads (item 18)
     - supported and measured: virus-independent check (four B runs, item 18)
   * - Scheme selection
     - supported and measured: -s auto picks A; B added for --virus both
     - supported and measured: B uses IBV-GA2; both adds it to chosen A scheme
     - supported and measured: -s auto observes sparse terminal reads
     - supported and measured: B-only uses IBV-GA2; both adds B to chosen A scheme
   * - Read handling and categories
     - supported and measured: placed reads; full/internal_5p/internal_3p/deletion/fragment plus unplaced_amplicon/unplaced_fragment
     - supported and measured: placed B amplicons; B segment numbering
     - supported and measured: fragments; seed search; 56.8% placed (12 runs)
     - supported and measured: fragments; 4 B/Victoria runs
   * - Nine amino-acid markers
     - supported and measured: located reads restrict marker search to segment
     - not applicable: nine markers are influenza A markers; B references have no marker anchors
     - supported and measured: --no-markers skips anchors (saves about 20%)
     - not applicable: influenza A markers; not useful for B sample
   * - HA cleavage site
     - supported and measured: full located reads on HA cleavage reference
     - not applicable: influenza B HA has no polybasic cleavage site
     - supported and measured: every read searched for HA anchor
     - not applicable: influenza B HA has no polybasic cleavage site
   * - Subtype or lineage
     - supported and measured: HA/NA subtype calls
     - supported and measured: B lineage reported where reference names it
     - supported and measured: reference-based subtype calls
     - supported but not measured: lineage calls; four B runs
   * - Evidence and tested datasets
     - 104 in-house; public ONT runs; simulated benchmark
     - real runs and divergent simulations (item 11)
     - public Illumina runs; item 18; 12 placement runs
     - four B/Victoria runs (listed in item 18); four error-setting runs
.. MATRIX END

The platform presets differ in several further ways. ``-e auto`` uses
20% errors for the Nanopore calibration path, with 30% selected when
the measured primer error rate reaches 4%; Illumina instead uses a fixed
15%. Four public fragmented influenza B runs measured 7–11% under a
30% allowance, which put primer matches at the left end of 27–32% of
reads. The 15% allowance retained 98.6–100% of primers at conserved
termini while reducing false internal-priming calls. See
:doc:`primers` for this calibration.

Illumina uses a 10-base primer window, minimum output length 1, no
adapter search, and seed-only placement unless
``--exhaustive-search`` is given. Nanopore defaults are a 100-base
window, minimum length 50, and adapter search. The platform check is
independent of virus type; ``-s auto`` chooses among influenza A
schemes, then adds IBV-GA2 when ``--virus`` permits B. With
``--virus b``, the B scheme is used directly.

Illumina is narrower because fragments usually lack primer ends and a
single coordinate on a segment. Junction calls require the distance
between mapped ends, so deletion junctions cannot generally be inferred
from a fragment. Cleavage-site search in the Illumina mode scans every
read; in the Nanopore mode it scans only full reads placed on the HA
cleavage reference. The nine markers are influenza A markers. A read
located on a segment is searched for the markers of that segment only,
on either platform. An Illumina fragment placed on no segment is searched
for all nine, in both orientations, and these fragments are where most of
the cost lies: in an H5N1 run 231,043 of the 232,514 reads searched for
the PB2-627 marker were unplaced. A read that is filtered out
(``--unplaced``, ``--chimeras`` or ``--deletions`` with ``filter``) is not
searched, so its marker values are not counted either.
``--no-markers`` turns off the whole search, along with all marker values
and marker-based report flags.

Measured on one machine (four pinned processors, input and output in
memory, median of 5 rounds; ``benchmark/marker_cost/``), wall seconds:

.. list-table::
   :header-rows: 1

   * - Data set
     - default
     - ``--no-markers``
     - saved
   * - H5N1, Illumina (1.2 M reads)
     - 16.19
     - 13.02
     - 20%
   * - H6N6, Illumina (divergent)
     - 7.11
     - 5.68
     - 20%
   * - Influenza B, Illumina
     - 181.8
     - 180.4
     - 1%
   * - H5N1, Nanopore
     - 2.71
     - 2.60
     - 4%

With ``--unplaced filter`` an H5N1 Illumina run takes 13.49 s instead of
16.47 s, since the filtered reads are no longer searched. Influenza B has
no marker anchors, so the search finds nothing there and costs nothing.

Not done: skipping the search in every read placed on no segment would
take an H5N1 Illumina run to 13.82 s (H6N6: 5.79 s), nearly the time
without markers. It would lose the markers of the reads that are
divergent or of another type: 6 of the 92,587 marker reads of the H5N1
run, and all 6 of the divergent H6N6 run. It is left out so that a
divergent strain keeps its markers. A test that rules out the reads
holding no piece of an anchor before aligning it finds the same markers
(compared on four runs), but takes longer than the aligner it spares (17.77 s
and 7.66 s on the first two runs), so it is not used.

Marker reading is enabled by default.
``--no-markers`` skips construction and searching of marker
anchors, reducing runtime at the cost of all marker values, marker-based
flags, and marker columns in reports. It does not change primer trimming,
placement, subtype calls, or the cleavage-site analysis.

Influenza B has no polybasic haemagglutinin cleavage site, and the nine
amino-acid markers are defined only for influenza A. For B samples those
outputs are not applicable, rather than missing measurements.
