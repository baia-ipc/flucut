# (c) 2026 Giorgio Gonnella
"""Run a shell command and report its time and memory.

The command is run with bash -c (pipes allowed); reported: the wall
time, the CPU time (user + system, of all its processes) and the peak
resident memory of its largest process (the maximum of ru_maxrss of the
children: for a pipeline, that of its largest stage, not their sum).

With MEASURE_CPUS in the environment (a list such as 0-3 or 4,6,8,10),
the command is confined to these processors, e.g. to measure on 4 cores
of a larger machine. On a shared machine other programs can still run
on them, so two more columns say how quiet the machine was: the load
average of the last minute when the command started (the whole
machine), and the CPU time spent on the processors of MEASURE_CPUS
during the command by other programs (their busy time in /proc/stat
minus the CPU time of the command; NA without MEASURE_CPUS). The
latter is close to 0 for a measurement which nothing disturbed.

Usage: python3 -I benchmark/scoring/measure.py <label> <command>
Output: a TSV line on the standard output: label, wall seconds, CPU
seconds, peak memory (MB), load average, other CPU seconds; the exit
status of the command is returned.
"""

import os
import resource
import subprocess
import sys
import time


def cpu_list(text):
  """The processors of a list such as 0-3 or 4,6,8,10."""
  cpus = set()
  for part in text.split(","):
    first, _, last = part.partition("-")
    cpus.update(range(int(first), int(last or first) + 1))
  return cpus


def busy_seconds(cpus):
  """The time the processors <cpus> have been busy (not idle, not
  waiting for input or output), in seconds, from /proc/stat."""
  ticks = os.sysconf("SC_CLK_TCK")
  busy = 0
  with open("/proc/stat") as f:
    for line in f:
      name, *fields = line.split()
      if name.startswith("cpu") and name[3:].isdigit() and \
          int(name[3:]) in cpus:
        values = [int(v) for v in fields]
        # user nice system idle iowait irq softirq steal ...
        busy += sum(values) - values[3] - values[4]
  return busy / ticks


def main():
  if len(sys.argv) != 3:
    sys.exit(__doc__)
  label, command = sys.argv[1:]
  cpus = None
  if os.environ.get("MEASURE_CPUS"):
    cpus = cpu_list(os.environ["MEASURE_CPUS"])
    os.sched_setaffinity(0, cpus)
  with open("/proc/loadavg") as f:
    load = float(f.read().split()[0])
  busy_start = busy_seconds(cpus) if cpus else 0
  start = time.monotonic()
  status = subprocess.call(["bash", "-c", "set -euo pipefail; " + command])
  wall = time.monotonic() - start
  busy = busy_seconds(cpus) - busy_start if cpus else 0
  usage = resource.getrusage(resource.RUSAGE_CHILDREN)
  cpu = usage.ru_utime + usage.ru_stime
  other = "%.2f" % max(busy - cpu, 0) if cpus else "NA"
  print("%s\t%.2f\t%.2f\t%.0f\t%.2f\t%s" % (
      label, wall, cpu, usage.ru_maxrss / 1024, load, other))
  sys.exit(status)


if __name__ == "__main__":
  main()
