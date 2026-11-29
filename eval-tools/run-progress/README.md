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
- `RUN_PROGRESS_UNIT`: the unit's name.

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

    setsid nohup nice -n 19 run-progress drive [--quiet 2] state/ units/ > /dev/null 2>&1 &

One per machine, detached from any session: it takes the next waiting
unit whose `machine` column names this host, whose `depends` (unit
names) are done and whose `units/<unit>.sh` exists, claims it with a
lock (`state/locks/<unit>`, a `mkdir`, so two drivers never take the
same unit), runs it, and goes on; with nothing ready it renders the page
each minute. `--quiet` applies to the units of group `1...`. Its
heartbeat is `state/drivers/<host>.json`; the page shows a driver silent
for five minutes as DEAD. A failed or interrupted unit is not retried:
`mark state/ <unit> waiting` releases it for the next driver.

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
