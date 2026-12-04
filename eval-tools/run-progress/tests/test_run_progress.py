"""run-progress: the states a unit goes through, on disk, and an
interruption that leaves the report saying where it was."""

import csv
import os
import signal
import subprocess
import sys
import time

TOOL = os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "run-progress")
PLAN = ("order\tgroup\tunit\tstudy\tarm\tmode\tmachine\tdepends\t"
        "expected\tcost\n"
        "1\ttimings\tquick\tbench\tall\trerun\thostA\t\tnothing\t1 s\n"
        "2\ttimings\tbroken\tbench\tall\trerun\thostA\t\tnothing\t1 s\n"
        "3\tchecks\tslow\tstudy\tuntrimmed\treused\thostB\t\tnothing\t1 h\n")
ENV = dict(os.environ, RUN_PROGRESS_HEARTBEAT="0.5",
           RUN_PROGRESS_BUILD="test-build", RUN_PROGRESS_HOSTS="off")


def tool(*args, **kw):
    return subprocess.run([sys.executable, TOOL, *args], env=ENV,
                          capture_output=True, text=True, **kw)


def state(folder) -> dict:
    with open(os.path.join(folder, "state.tsv")) as handle:
        return {r["unit"]: r for r in csv.DictReader(handle,
                                                     delimiter="\t")}


def setup(tmp_path):
    plan = tmp_path / "plan.tsv"
    plan.write_text(PLAN)
    folder = str(tmp_path / "state")
    assert tool("init", folder, str(plan)).returncode == 0
    return folder, plan


def test_init_lists_every_unit_waiting(tmp_path):
    folder, _ = setup(tmp_path)
    rows = state(folder)
    assert [rows[u]["state"] for u in ("quick", "broken", "slow")] == \
        ["waiting"] * 3
    assert rows["slow"]["mode"] == "reused"
    page = open(os.path.join(folder, "progress.html")).read()
    assert "http-equiv='refresh'" in page and "0 / 3" in page


def test_done_and_failed_with_their_outcome(tmp_path):
    folder, _ = setup(tmp_path)
    ok = tool("run", folder, "quick", "--", "bash", "-c",
              'echo "NA depth 26462 -> 25646" > "$RUN_PROGRESS_OUTCOME"')
    assert ok.returncode == 0
    bad = tool("run", folder, "broken", "--", "bash", "-c",
               "echo working; echo 'no such file' >&2; exit 3")
    assert bad.returncode == 3
    rows = state(folder)
    assert rows["quick"]["state"] == "done"
    assert rows["quick"]["outcome"] == "NA depth 26462 -> 25646"
    assert rows["quick"]["build"] == "test-build" and rows["quick"]["end"]
    assert rows["broken"]["state"] == "failed"
    assert rows["broken"]["outcome"] == "exit 3: no such file"


def test_init_again_keeps_the_states(tmp_path):
    folder, plan = setup(tmp_path)
    tool("run", folder, "quick", "--", "true")
    tool("init", folder, str(plan))
    assert state(folder)["quick"]["state"] == "done"


def test_killed_run_shows_as_interrupted(tmp_path):
    folder, _ = setup(tmp_path)
    runner = subprocess.Popen([sys.executable, TOOL, "run", folder, "slow",
                               "--", "sleep", "60"], env=ENV)
    time.sleep(1.5)
    assert state(folder)["slow"]["state"] == "running"
    os.kill(runner.pid, signal.SIGKILL)        # no chance to write an end
    runner.wait()
    time.sleep(2)                               # heartbeat goes stale
    assert tool("render", folder).returncode == 0
    row = state(folder)["slow"]
    assert row["state"] == "interrupted"
    assert "no heartbeat since" in row["outcome"] and row["start"]
    assert "interrupted" in open(os.path.join(folder,
                                              "progress.html")).read()
    # started again, it runs as a second attempt
    tool("run", folder, "slow", "--", "true")
    row = state(folder)["slow"]
    assert row["state"] == "done" and row["attempts"] == "2"


def test_terminated_run_is_failed_and_its_command_stopped(tmp_path):
    folder, _ = setup(tmp_path)
    runner = subprocess.Popen([sys.executable, TOOL, "run", folder, "slow",
                               "--", "sleep", "60"], env=ENV)
    time.sleep(1.5)
    runner.send_signal(signal.SIGTERM)
    assert runner.wait(timeout=10) != 0
    row = state(folder)["slow"]
    assert row["state"] == "failed" and row["outcome"].startswith("signal")


def test_mark(tmp_path):
    folder, _ = setup(tmp_path)
    assert tool("mark", folder, "slow", "skipped", "not needed").returncode \
        == 0
    assert state(folder)["slow"]["outcome"] == "not needed"
    assert tool("mark", folder, "slow", "lost").returncode != 0


def test_driver_runs_ready_units_in_order_and_survives_its_death(tmp_path):
    host = __import__("socket").gethostname().split(".")[0]
    plan = tmp_path / "plan.tsv"
    plan.write_text(PLAN.replace("hostA", host).replace("hostB", host)
                    .replace("\tbroken\tbench\tall\trerun\t" + host + "\t\t",
                             "\tbroken\tbench\tall\trerun\t" + host
                             + "\tslow\t"))
    folder = str(tmp_path / "state")
    units = tmp_path / "units"
    units.mkdir()
    (units / "quick.sh").write_text("true\n")
    (units / "slow.sh").write_text("sleep 60\n")
    (units / "broken.sh").write_text("true\n")
    tool("init", folder, str(plan))
    driver = subprocess.Popen([sys.executable, TOOL, "drive", folder,
                               str(units)], env=ENV, start_new_session=True)
    time.sleep(3)
    rows = state(folder)
    assert rows["quick"]["state"] == "done"
    assert rows["slow"]["state"] == "running"
    assert rows["broken"]["state"] == "waiting"     # depends on slow
    os.killpg(driver.pid, signal.SIGKILL)           # driver and unit die
    driver.wait()
    time.sleep(3)
    tool("render", folder)
    assert state(folder)["slow"]["state"] == "interrupted"
    page = open(os.path.join(folder, "progress.html")).read()
    assert "DEAD" in page or "units" in page


def test_reuse_links_and_cpu_on_the_page(tmp_path):
    folder, _ = setup(tmp_path)
    report = tmp_path / "out" / "report.html"
    script = (
        f'mkdir -p {report.parent}; echo x > {report}; '
        'printf "untrimmed IRMA\\treused\\t12.5\\tread counts match\\n'
        'flucut IRMA\\trerun\\t\\t\\n" > "$RUN_PROGRESS_REUSE"; '
        f'printf "report\\t{report}\\tlive\\ntable\\t{tmp_path}/out/t.tsv'
        '\\tend\\n" > "$RUN_PROGRESS_LINKS"')
    assert tool("run", folder, "quick", "--", "bash", "-c",
                script).returncode == 0
    rows = state(folder)
    assert rows["quick"]["cpu_hours"] != ""
    assert rows["quick"]["nice"] == str(os.nice(0))
    page = open(os.path.join(folder, "progress.html")).read()
    assert "12.5 h saved" in page and "read counts match" in page
    assert "href='../out/report.html'" in page       # relative to the page
    assert "written when the unit ends" in page      # t.tsv does not exist
    assert "not final" not in page                   # done: no mark


def test_driver_runs_units_side_by_side_but_a_timing_alone(tmp_path):
    host = __import__("socket").gethostname().split(".")[0]
    plan = tmp_path / "plan.tsv"
    plan.write_text(
        "order\tgroup\tunit\tstudy\tarm\tmode\tmachine\tdepends\t"
        "expected\tcost\n"
        f"1\t2 long\ta\ts\tx\trerun\t{host}\t\t\t\n"
        f"2\t2 long\tb\ts\tx\trerun\t{host}\t\t\t\n"
        f"3\t1 timings\tt\ts\tx\trerun\t{host}\t\t\t\n")
    folder = str(tmp_path / "state")
    units = tmp_path / "units"
    units.mkdir()
    for name in "abt":
        (units / f"{name}.sh").write_text("sleep 4\n")
    tool("init", folder, str(plan))
    env = dict(ENV, RUN_PROGRESS_HEARTBEAT="0.1",   # settle 0.4 s
               RUN_PROGRESS_BUSY="1000")         # whatever the host's load
    driver = subprocess.Popen([sys.executable, TOOL, "drive", "--slots", "3",
                               "--reserve", "0", folder, str(units)],
                              env=env, start_new_session=True)
    try:
        time.sleep(2)
        tool("render", folder)
        rows = state(folder)
        assert rows["a"]["state"] == rows["b"]["state"] == "running"
        assert rows["t"]["state"] == "waiting"          # not beside them
        assert int(rows["a"]["nice"]) == 19 and rows["t"]["nice"] == ""
    finally:
        os.killpg(driver.pid, signal.SIGKILL)


def test_rough_hours_of_the_plan_costs():
    sys.path.insert(0, os.path.dirname(TOOL))
    from progress_page import cost_hours
    assert cost_hours("3 h wall + 1 h timings") == 4
    assert cost_hours("~150 h IRMA, wall ~1.5 days") == 36
    assert cost_hours("30 min") == 0.5
    assert cost_hours("") == 1
