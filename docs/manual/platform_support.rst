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
     - supported and measured: --markers off skips anchors (saves about 6%)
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
cleavage reference. The nine markers are influenza A markers.

Markers are read only in reads located on a segment, on either platform,
and only for the markers of that segment. A read placed on no segment is
not searched, and a read that is filtered out (``--unplaced``,
``--chimeras`` or ``--deletions`` with ``filter``) is not searched
either. ``--markers off`` turns off the whole search, along with all
marker values and marker-based report flags, and does not change primer
trimming, placement, subtype calls or the cleavage-site analysis.
``--markers on`` is the default.

What this means for a divergent strain, or for influenza B reads scored
against influenza A references: such reads are more likely to be placed
on no segment, and a read placed on no segment contributes no marker. A
divergent sample can therefore lose markers that a search of all reads
would have found. In a divergent H6N6 Illumina run, 6 reads carried a
marker when every read was searched, and none when only located reads
were; in an H5N1 run 6 of 92,587 marker reads were lost (0.006%), and no
marker value changed. Influenza B has no marker anchors, so nothing is
lost there.

Searching all nine markers in both orientations in the unplaced Illumina
fragments was most of the marker cost: in an H5N1 run 231,043 of the
232,514 reads searched for the PB2-627 marker were unplaced.

Measured on one machine (four pinned processors, input and output in
memory, median of 3 to 5 rounds; ``benchmark/marker_cost/``), wall
seconds:

.. list-table::
   :header-rows: 1

   * - Data set
     - ``--markers on``
     - ``--markers off``
     - on, with unplaced reads searched
   * - H5N1, Illumina (1.2 M reads)
     - 13.82
     - 13.02
     - 16.19
   * - H6N6, Illumina (divergent)
     - 5.79
     - 5.68
     - 7.11
   * - Influenza B, Illumina
     - 180.9
     - 180.4
     - 181.8
   * - H5N1, Nanopore
     - 2.71
     - 2.60
     - 2.71

The last column is what a search of the unplaced reads costs and is not
done. A test that rules out a read holding no piece of an anchor before
the alignment finds the same markers (compared on four runs), but takes
longer than the aligner it spares (17.77 s against 16.19 s on the H5N1
run), so it is not used.

Influenza B has no polybasic haemagglutinin cleavage site, and the nine
amino-acid markers are defined only for influenza A. For B samples those
outputs are not applicable, rather than missing measurements.
