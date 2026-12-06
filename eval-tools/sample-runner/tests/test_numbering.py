"""The residues of a chosen reference numbered on the record of the
numbering set closest to it."""

from Bio.Seq import Seq

from sample_runner import coding
from sample_runner.numbering import NumberingSet

# an H5 HA around its cleavage site: REKRRKR, and the 2.3.4.4b form
# RERRRRKR, one residue longer; HA2 begins with GLFGAIAG
SHORT = "MEKIVLLLAIVSLVKSDQICIGYHANNSTEQVDTIMEKNVTVTHAQDILEKTHNGKL" \
    "LATGLRNSPLREKRRKRGLFGAIAGFIEGGWQGMVDGWYGYHHSNEQGSGYAADKESTQKA"
LONG = SHORT.replace("PLREKRRKR", "PQRERRRRKR")
OTHER = "MSLLTEVETPIRNEWGCRCNDSSDPLVVAASIIGILHLILWILDRLFFKCIYRFFEH" \
    "GLKRGPSTEGVPESMREEYRKEQQSAVDADDSHFVSIELE"


def cds(protein):
    """A coding sequence for a protein (one codon per residue)."""
    table = {a: c for c, a in [(c, str(Seq(c).translate())) for c in (
        a + b + d for a in "ACGT" for b in "ACGT" for d in "ACGT")]}
    return "".join(table[a] for a in protein) + "TAA"


def numbering_set(tmp_path):
    fasta = tmp_path / "numbering.fasta"
    fasta.write_text(f">H5\n{cds(SHORT)}\n>M2\n{cds(OTHER)}\n")
    return NumberingSet(str(fasta))


def test_an_insertion_takes_a_letter(tmp_path):
    name, numbers = numbering_set(tmp_path).number(cds(LONG))
    assert name == "H5"
    glf = LONG.find("GLFGAIA") + 1
    assert numbers[glf] == str(SHORT.find("GLFGAIA") + 1)
    assert numbers[glf + 5] == str(SHORT.find("GLFGAIA") + 6)
    assert numbers[1] == "1"
    assert sum(n.endswith("a") for n in numbers.values()) == 1


def test_the_same_protein_keeps_its_numbers(tmp_path):
    name, numbers = numbering_set(tmp_path).number(cds(SHORT))
    assert name == "H5"
    assert all(numbers[r] == str(r) for r in range(1, len(SHORT) + 1))


def test_without_a_set_the_reference_numbers_its_residues(tmp_path):
    fasta = tmp_path / "chosen.fasta"
    fasta.write_text(f">chosen\nAAA{cds(LONG)}\n")
    plain = coding.Reference(str(fasta), "chosen")
    assert plain.numbered_on == "chosen" and plain.number(352) == "352"
    numbered = coding.Reference(str(fasta), "chosen",
                                numbering=numbering_set(tmp_path))
    glf = LONG.find("GLFGAIA") + 1
    assert numbered.numbered_on == "H5"
    assert numbered.number(glf) == str(SHORT.find("GLFGAIA") + 1)
