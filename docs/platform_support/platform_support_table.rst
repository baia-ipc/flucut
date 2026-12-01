.. list-table::
   :header-rows: 1
   :widths: 14 22 22 22 22

   * - Capability
     - Nanopore / influenza A
     - Nanopore / influenza B
     - Illumina / influenza A
     - Illumina / influenza B
   * - Detection and defaults
     - supported and measured: -p auto works for A
     - supported and measured: -p auto is virus-independent (real and simulated runs)
     - supported and measured: -p auto
     - supported and measured: virus-independent check
   * - Scheme selection
     - supported and measured: -s auto picks A; B added for --virus both
     - supported and measured: B uses IBV-GA2; both adds it to chosen A scheme
     - supported and measured: -s auto observes sparse terminal reads
     - supported and measured: B-only uses IBV-GA2; both adds B to chosen A scheme
   * - Read handling and categories
     - supported and measured: placed reads; full/internal/internal_3p/deletion/fragment plus unplaced_amplicon/unplaced_fragment
     - supported and measured: placed B amplicons; B segment numbering
     - supported and measured: fragments; seed search; a minority of reads placed
     - supported and measured: fragments
   * - Nine amino-acid markers
     - supported and measured: located reads restrict marker search to segment
     - not applicable: nine markers are influenza A markers; B references have no marker anchors
     - supported and measured: --markers off skips anchors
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
     - supported but not measured: lineage calls
   * - Evidence and tested datasets
     - in-house and public nanopore runs; simulated benchmark
     - real runs and divergent simulations
     - public Illumina runs
     - B/Victoria runs; error-setting runs
