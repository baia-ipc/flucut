"""The quietest processors of the machine, and waiting until they are quiet.

The busy share of a processor is the share of a sampling window it
spent neither idle nor waiting for input or output (/proc/stat).

Usage:
  quiet_cpus.py choose <n> <seconds>
      the <n> processors of one NUMA node with the lowest busy share over
      <seconds>, as a list for MEASURE_CPUS (e.g. 28,29,30,31), then a
      tab and their busy shares
  quiet_cpus.py wait <cpus> <max busy share> <max wait seconds>
      waits until the processors <cpus> are busy at most <max busy
      share> over 5 seconds (each), checking every 30 seconds, at most
      <max wait seconds>; prints the seconds waited and the busy share
      found, and exits with 1 if it gave up
"""

import glob
import os
import sys
import time


def busy_ticks():
  """(busy, total) ticks of each processor."""
  out = {}
  with open("/proc/stat") as f:
    for line in f:
      name, *fields = line.split()
      if name.startswith("cpu") and name[3:].isdigit():
        v = [int(x) for x in fields]
        out[int(name[3:])] = (sum(v) - v[3] - v[4], sum(v))
  return out


def busy_share(seconds):
  a = busy_ticks()
  time.sleep(seconds)
  b = busy_ticks()
  return {c: (b[c][0] - a[c][0]) / max(b[c][1] - a[c][1], 1) for c in a}


def nodes():
  """The processors of each NUMA node (one node if none is described)."""
  out = []
  for path in sorted(glob.glob("/sys/devices/system/node/node[0-9]*")):
    with open(path + "/cpulist") as f:
      out.append(cpu_list(f.read().strip()))
  return out or [sorted(os.sched_getaffinity(0))]


def cpu_list(text):
  cpus = []
  for part in text.split(","):
    first, _, last = part.partition("-")
    cpus += range(int(first), int(last or first) + 1)
  return cpus


def choose(n, seconds):
  share = busy_share(seconds)
  best = None
  for node in nodes():
    quiet = sorted(node, key=lambda c: (share[c], c))[:n]
    key = sum(share[c] for c in quiet)
    if len(quiet) == n and (best is None or key < best[0]):
      best = (key, sorted(quiet))
  cpus = best[1]
  print("%s\t%s" % (",".join(map(str, cpus)),
                    ",".join("%.3f" % share[c] for c in cpus)))


def wait(cpus, max_share, max_wait):
  start = time.monotonic()
  while True:
    share = busy_share(5)
    worst = max(share[c] for c in cpus)
    waited = time.monotonic() - start
    if worst <= max_share:
      print("%.0f\t%.3f" % (waited, worst))
      return 0
    if waited >= max_wait:
      print("%.0f\t%.3f" % (waited, worst))
      return 1
    time.sleep(25)


def main():
  args = sys.argv[1:]
  if len(args) == 3 and args[0] == "choose":
    choose(int(args[1]), float(args[2]))
  elif len(args) == 4 and args[0] == "wait":
    sys.exit(wait(cpu_list(args[1]), float(args[2]), float(args[3])))
  else:
    sys.exit(__doc__)


if __name__ == "__main__":
  main()
