"""The parameters of an IRMA run that decide what an assembler keeps of
the reads: the minimum read length (MIN_LEN) and the consensus support
(MIN_CONS_SUPPORT).

They are read from the `logs/run_info.txt` of an IRMA run (the values
the run used) or from a parameter file of an IRMA module
(`modules/FLU/config/FLU-minion.sh`). A parameter file sets only what it
changes: the rest is the module's own default (`modules/FLU/init.sh`),
which is read first when the file lies in the `config` directory of a
module. The values differ by sequencing platform (150 for FLU-minion,
75 for FLU-lowQC, 125 for the module default), so they are never assumed.
"""

import os
import re

KEYS = ("MIN_LEN", "MIN_CONS_SUPPORT")
_ASSIGNMENT = re.compile(r"^\s*([A-Z_0-9]+)=([^\s#]*)")


def _from_shell(path: str) -> dict[str, str]:
    """KEY=VALUE lines of a shell parameter file (comments after #)."""
    out = {}
    with open(path) as handle:
        for line in handle:
            match = _ASSIGNMENT.match(line)
            if match:
                out[match.group(1)] = match.group(2).strip("\"'")
    return out


def _from_run_info(path: str) -> dict[str, str]:
    """The `name<TAB>KEY<TAB>value` lines of the run_info.txt of a run."""
    out = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 3 and fields[1] in KEYS:
                out[fields[1]] = fields[2]
    return out


def read_parameters(path: str) -> dict[str, int]:
    """MIN_LEN and MIN_CONS_SUPPORT (those the file or its module give)
    from a run_info.txt or a parameter file of a module."""
    if os.path.basename(path) == "run_info.txt":
        found = _from_run_info(path)
    else:
        found = {}
        init = os.path.join(os.path.dirname(os.path.abspath(path)), "..",
                            "init.sh")
        if os.path.basename(os.path.dirname(os.path.abspath(path))) \
                == "config" and os.path.exists(init):
            found.update(_from_shell(init))
        found.update(_from_shell(path))
    out = {}
    for key in KEYS:
        if key in found:
            try:
                out[key] = int(found[key])
            except ValueError:
                raise ValueError(f"{path}: {key}={found[key]} is not a "
                                 "number") from None
    if "MIN_LEN" not in out:
        raise ValueError(f"{path}: no MIN_LEN (give a run_info.txt of an "
                         "IRMA run, or a parameter file of an IRMA module)")
    return out
