# run-progress

Keeps the progress of a long batch of units of work on disk and shows it
as a web page that reloads itself. Use it for runs that take days, are
spread over several machines and may be stopped and resumed: the page
always says what is done, what is running, what failed and what each
unit gave, without anyone having to ask.

It needs only Python 3 (no packages).

## Quick start

A plan lists the units, one row each, tab-separated:

    order  group    unit          study      arm        mode    machine  depends  expected        cost
    1      timings  trimmers      trimmers   all        rerun   hostA             1-5% faster     3 h
    2      inhouse  irma_raw      inhouse    untrimmed  reused  hostB             nothing moves   20 min

Then:

    run-progress init state/ plan.tsv                 # every unit waiting
    run-progress run state/ trimmers -- bash units/trimmers.sh
    run-progress show state/                          # counts, running, failed

Open `state/progress.html` in a browser; it reloads every minute.

## Commands

| command | what it does |
|---|---|
| `init <state> <plan.tsv>` | a waiting record for each unit not yet known; for known units the plan columns are updated and the state kept, so the plan can be edited while the batch runs |
| `run [--quiet <load>] <state> <unit> -- <command>` | runs the command as the unit: records the start, a heartbeat each minute, and the end with what came of it |
| `mark <state> <unit> <state> [<outcome>]` | sets a state by hand: `waiting`, `running`, `done`, `failed` or `skipped` |
| `render <state>` | writes `state.tsv` and `progress.html` from the unit records |
| `show <state>` | the counts by state, and the units running, failed or interrupted |

`run` sets, for the command:

- `RUN_PROGRESS_OUTCOME`: a file. Write the one line of what came of the
  unit to it (for example `NA depth 26462 -> 25646` or `reused: 104 of
  104 read counts match`); it becomes the unit's outcome. A failed unit
  without one gets the last line of its log.
- `RUN_PROGRESS_REUSE`: a file. One line per arm of the unit that was
  reused or run again, tab-separated: the arm, `reused` or `rerun`, the
  hours the reuse saved (what the reused run cost when it was made), and
  what the reuse was checked against. The page shows the arms of each
  unit and, on top, the hours saved by reuse against what the finished
  units would have cost without it.
- `RUN_PROGRESS_LINKS`: a file. One line per report, table or figure of
  the unit: a label, the path, and `live` (updated while the unit runs)
  or `end` (written at its end). Write it at the start: the page links
  each file as soon as it exists, marked "not final" until the unit is
  done, and names a file not yet written instead of linking it. Paths
  are shown relative to the page. Label a link to the results the unit
  replaced with "previous".
- `RUN_PROGRESS_UNIT`: the unit's name.

The record also keeps the CPU hours of the command (of the processes it
waited for; not of work it started on other machines) and its
niceness.

The command's output goes to `<state>/logs/<unit>.log`. `--quiet <load>`
waits until the load of the last minute is below `<load>` before
starting, and records the load at the start and end; use it for timings,
which are wrong on a busy machine, not only slow.

Each record also carries the build (flucut's tag and the checksum of the
program, `$FLUCUT` or `bin/flucut` of this repository, or
`RUN_PROGRESS_BUILD`) and the commit of the repository when the unit
started. A change to the code that does not touch flucut changes the
commit but not the build, so it is visible which results came before
it, without making them stale.

## The driver

    setsid nohup run-progress drive [--quiet 2] state/ units/ > /dev/null 2>&1 &

One per machine, detached from any session: it takes the next waiting
unit whose `machine` column names this host, whose `depends` (unit
names) are done and whose `units/<unit>.sh` exists, claims it with a
lock (`state/locks/<unit>`, a `mkdir`, so two drivers never take the
same unit), runs it, and goes on; with nothing ready it renders the page
each minute. `--quiet` applies to the units of group `1...`, the timings. Start the
driver at normal priority: it runs the timings so (a niced timing
measures the scheduler as much as the program) and every other unit at
niceness 19, giving way to anyone else's work.

`--slots <n>` lets a driver run up to n units at once (default 1). It
starts another only while the available memory stays above
`--reserve` of the total (default 0.25), the load stays below 3/4 of
the processors (ours and anyone else's), and the last unit started has
had four heartbeats to settle. A timing unit (group `1...`) starts only
when nothing else of the batch runs on the host, and nothing starts
beside it. The page shows, for each driver, how many units it runs and
why it holds back a new one. Its
heartbeat is `state/drivers/<host>.json`; the page shows a driver silent
for five minutes as DEAD. A failed or interrupted unit is not retried:
`mark state/ <unit> waiting` releases it for the next driver.

## The machines

At every render the page writes the status of its own host to
`state/hosts/<host>.json` (or `RUN_PROGRESS_HOSTS`) and shows all hosts
on top: the load against the processors, how busy they were since the
last render, free memory and `/dev/shm`, the users taking more than half
a processor (so other people's work is visible), and the same per NUMA
node (its processors busy, its free and reclaimable memory). A host not
heard from for five minutes is marked stale.

## The reports

Every 10 minutes the page also writes `state/reports/index.html`, linked
from its header: every output folder of a unit and the HTML reports in
it, beside those of the results it replaced. The folders are found by
the mark a unit leaves when it moves the stored results aside
(`<folder>/previous_results/.moved_aside_by`, its first line the unit), so
a study's reports are listed from its start without naming them
anywhere; `state/reports/<unit>/` holds a link to each of its folders.
The places searched are `RUN_PROGRESS_REPORT_ROOTS` (relative to the
drivers' working folder). Reports of a unit not done are marked not
final.

## Rough ETAs

The page gives every unit not finished a rough end time, and the end of
the whole batch on top. A unit's duration is the plan's `cost` (the wall
time where it says `wall ~1.5 days`, else the sum of the times it
gives, 1 h if none): a running unit ends at its start plus that, a
waiting one is queued on its hosts (with the slots of their drivers) in
plan order, after its dependencies. A running unit with a probe,
`units/<unit>.progress.sh` (the units folder of the drivers' working
folder, or `RUN_PROGRESS_UNITS`), is timed by its measured progress
instead: the probe prints "done total" (e.g. samples finished of 104),
and the end is its start plus its elapsed time divided by the fraction
done; the page shows "done of total" beside its state. A running unit
without a probe that has passed its cost gets a quarter of its elapsed
time more. The page module is read anew at every render, so probes and
page changes apply without restarting the drivers.

## Interruptions

Each unit writes only its own file, `<state>/units/<unit>.json`, and
replaces it whole, so units on several machines sharing the state
folder never write the same file, and a reader never sees half a
record. A unit stopped by a signal ends as `failed` with the signal; its
command is stopped with it. A unit killed outright (`kill -9`, a machine
going down) cannot write an end: its heartbeat stops, and three minutes
later the page shows it as `interrupted`, with the time it was last seen
and on which machine. Running it again starts a new attempt.

## Tests

    python3 -m pytest -q tests

They include a run killed with `kill -9` halfway.
