"""Tests of the tables of flucut's summaries."""

from studylib import flucut_tables


def summary():
  segment = {"segment": 4, "gene": "HA", "reference": "R4",
             "state": "complete", "mean_depth": 100, "covered": 1.0,
             "internal_5p": 0.01, "deletion": 0.0}
  group = {
    "name": "a_1", "markers": [],
    "sample": {"segments": [segment], "virus": "B", "subtype": "",
               "state": "typed", "segments_complete": 8,
               "flags": ["no_primer"]},
    "reads": {"in": 10, "bases_in": 1000, "bases_written": 990},
    "ends": {"left": {"terminal": 1, "internal": 1, "unknown": 8},
             "right": {"terminal": 0, "internal": 0, "unknown": 10}},
    "written_by_category": {"terminal_5p": 1, "internal_5p": 1,
                            "internal_3p": 0, "deletion": 0, "fragment": 8,
                            "unplaced_amplicon": 0, "unplaced_fragment": 0},
    "internal_sites": [{"reference": "R4", "end": "left",
                        "position": 1317, "from": 1316, "to": 1318,
                        "reads": 5}],
    "cleavage_site": {"protein": "PAKLLKER", "support": 0.95,
                      "verdict": "firm"}}
  return {"settings": {"max_errors": {"value": 0.15, "mode": "fixed"}},
          "groups": [group]}


def test_rows_of_one_sample():
  runs, segments, sites = flucut_tables.rows("s", summary())
  assert len(runs[0]) == len(flucut_tables.RUNS)
  assert runs[0][5] == "0.0100" and runs[0][19] == "1.0000"
  assert runs[0][-4:] == ["PAKLLKER", 0.95, "firm", 0]
  assert segments[0][:4] == ["s", "a_1", 4, "HA"]
  assert sites[0][2] == "HA" and sites[0][-1] == 5



def test_summary_with_other_spellings_of_the_names():
  old = summary()
  group = old["groups"][0]
  group["written_by_category"] = {
    "full": 1, "internal": 1, "deletion": 0, "fragment": 8,
    "unplaced": 0, "unknown": 0}
  group["sample"]["segments"][0]["internal"] = (
    group["sample"]["segments"][0].pop("internal_5p"))
  runs, segments, _ = flucut_tables.rows("s", old)
  head = flucut_tables.RUNS.index("terminal_5p")
  assert runs[0][head:head + 7] == [1, 1, 0, 0, 8, 0, 0]
  assert segments[0][8] == 0.01
