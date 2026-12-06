"""One codon located in a consensus, and the shares of the codons."""

from sample_runner.codon_site import (SiteSpec, depth_table, fractions,
                                      locate)

# a coding sequence of 8 codons; the residue read is the 4th (ATA, I)
CDS = "ATG" "GGC" "CTG" "ATA" "GCC" "TTC" "GGA" "TAA"
SPEC = SiteSpec(reference="", record="", gene="HA", residue=4,
                motif=(3, 5), codons=["AAA", "ATA"], primed_codon="AAA")


def test_codon_found_after_an_insertion():
    consensus = "TTTTT" + CDS[:6] + "C" + CDS[6:] + "TTTTT"
    site = locate(consensus, CDS, SPEC)
    assert site.codon == "ATA" and site.aa == "I"
    assert site.motif == "LIA" and site.status == "ok"


def test_ambiguous_codon_gives_both_residues():
    site = locate(CDS[:9] + "AWA" + CDS[12:], CDS, SPEC)
    assert site.aa == "I/K"


def test_fractions_and_origin():
    counts = {"reads_at_codon": 10, "AAA": 6, "ATA": 4, "other": 0,
              "primer_start": 6, "primer_start_AAA": 6}
    assert fractions(counts, SPEC) == {
        "fraction_K": 0.6, "fraction_I": 0.4, "primer_fraction": 0.6,
        "origin": "primer"}
    assert fractions({"reads_at_codon": 0}, SPEC) == {}


def test_depth_table_keeps_the_segment_name_na(tmp_path):
    (tmp_path / "tables").mkdir()
    (tmp_path / "tables" / "A_NA-coverage.txt").write_text(
        "Reference_Name\tPosition\tCoverage Depth\nNA\t1\t10\nNA\t2\t\n")
    table = depth_table(str(tmp_path), "A_NA")
    assert list(table["Reference_Name"]) == ["NA", "NA"]
    assert table["Coverage Depth"].isna().tolist() == [False, True]
