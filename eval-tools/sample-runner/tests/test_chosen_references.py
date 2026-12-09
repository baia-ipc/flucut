"""The references chosen from the reads of a sample."""

import json

from sample_runner.coding import chosen_from_choice


def test_records_without_a_segment_are_left_out(tmp_path):
    fasta = tmp_path / "references.fasta"
    fasta.write_text(">a\nACGT\n")
    (tmp_path / "references.json").write_text(json.dumps({"references": [
        {"segment": 1, "name": "a"}, {"segment": 4, "name": "b"},
        {"segment": None, "name": "c"}]}))
    path, names, sites = chosen_from_choice(str(fasta))
    assert path == str(fasta) and sites == {}
    assert names == {1: "a", 4: "b"}
