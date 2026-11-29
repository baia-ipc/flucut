"""How long the steps of the samples took.

The time of a step is the wall-clock time /usr/bin/time writes at the
end of its log; for a step without it (the site analysis), the times of
the "started" and "done" lines of the batch logs of the runners
(<logs>/batch_*.log).
"""

import glob
import os
import re
from datetime import datetime

_EVENT = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\.\d+ .* - "
                    r"(\S+/barcode\d+): (\w+) (started|done|FAILED)\b")
_WALL = re.compile(r"Elapsed \(wall clock\) time.*: (?:(\d+):)?(\d+):"
                   r"([\d.]+)")


def batch_events(logs):
  """Last start and end time of each (sample, step log name), from the
  batch logs of the runners in <logs>."""
  starts, ends = {}, {}
  for path in sorted(glob.glob(os.path.join(logs, "batch_*.log"))):
    with open(path, errors="replace") as handle:
      for line in handle:
        m = _EVENT.match(line.rstrip())
        if not m or m.group(4) == "FAILED":
          continue
        when = datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")
        target = starts if m.group(4) == "started" else ends
        key = (m.group(2), m.group(3))
        if key not in target or when > target[key]:
          target[key] = when
  return starts, ends


def wall_seconds(log):
  """The wall-clock time /usr/bin/time wrote at the end of <log>."""
  try:
    with open(log, errors="replace") as handle:
      found = _WALL.findall(handle.read())
  except OSError:
    return None
  if not found:
    return None
  h, m, s = found[-1]
  return int(h or 0) * 3600 + int(m) * 60 + float(s)


def fmt(seconds):
  if seconds is None:
    return "?"
  minutes = round(seconds / 60)
  if minutes < 60:
    return f"{max(minutes, 1)}m"
  return f"{minutes // 60}h{minutes % 60:02d}"
