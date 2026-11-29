"""Pack the report with the flucut reports of the runs it links to into
one zip file, to send it: unzipped anywhere, the links still work.

The zip holds one folder, <name>/:
  <report>.html                 the report (links rewritten)
  runs/<run>/flucut_report.html
  runs/<run>/flucut_dashboard.html

Usage: bundle_report.py <report.html> <zip>
"""

import os
import re
import sys
import zipfile

RUN_FILES = ("flucut_report.html", "flucut_dashboard.html")
# links of the report to the run reports: <path>/<run>/flucut_batch/<file>
_LINK = re.compile(r'href="([^"]*?)/([^/"]+)/flucut_batch/([^/"]+)"')


def main(report, out):
  folder = os.path.splitext(os.path.basename(out))[0]
  base = os.path.dirname(os.path.abspath(report))
  with open(report) as handle:
    page = handle.read()
  found = {(prefix, run) for prefix, run, name in _LINK.findall(page)
           if name in RUN_FILES}
  where = {run: os.path.join(base, prefix, run, "flucut_batch")
           for prefix, run in found}
  page = _LINK.sub(r'href="runs/\2/\3"', page)
  missing = []
  with zipfile.ZipFile(out + ".part", "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr(f"{folder}/{os.path.basename(report)}", page)
    for run, path in sorted(where.items()):
      for name in RUN_FILES:
        if os.path.exists(os.path.join(path, name)):
          z.write(os.path.join(path, name), f"{folder}/runs/{run}/{name}")
        else:
          missing.append(os.path.join(path, name))
  os.replace(out + ".part", out)
  size = os.path.getsize(out) / 1e6
  print(f"{out}: the report and {len(where)} runs, {size:.1f} MB")
  for path in missing:
    print(f"not found (its link will not work): {path}")


if __name__ == "__main__":
  main(sys.argv[1], sys.argv[2])
