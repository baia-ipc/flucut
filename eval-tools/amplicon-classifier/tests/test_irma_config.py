import pytest

from amplicon_classifier.irma_config import read_parameters


def test_run_info_gives_the_values_the_run_used(tmp_path):
    path = tmp_path / "run_info.txt"
    path.write_text("minimum_read_length\tMIN_LEN\t150\n"
                    "minimum_consensus_support\tMIN_CONS_SUPPORT\t50\n"
                    "alternative_count\tMIN_CA\t20\n")
    assert read_parameters(str(path)) == {"MIN_LEN": 150,
                                          "MIN_CONS_SUPPORT": 50}


def test_a_parameter_file_overrides_the_default_of_its_module(tmp_path):
    config = tmp_path / "FLU" / "config"
    config.mkdir(parents=True)
    (tmp_path / "FLU" / "init.sh").write_text(
        "MIN_LEN=125              # minimum read length\n"
        "MIN_CONS_SUPPORT=1\n")
    (config / "FLU-minion.sh").write_text(
        'PARAM_FILE_NAME="FLU MinION"\nMIN_LEN=150\t\t# reads\n')
    (config / "FLU-ref.sh").write_text("SORT_PROG=BLAT\n")
    assert read_parameters(str(config / "FLU-minion.sh")) == {
        "MIN_LEN": 150, "MIN_CONS_SUPPORT": 1}
    # a file without MIN_LEN: the default of the module
    assert read_parameters(str(config / "FLU-ref.sh"))["MIN_LEN"] == 125


def test_a_file_without_a_minimum_length_is_refused(tmp_path):
    path = tmp_path / "other.sh"
    path.write_text("SORT_PROG=BLAT\n")
    with pytest.raises(ValueError, match="MIN_LEN"):
        read_parameters(str(path))
