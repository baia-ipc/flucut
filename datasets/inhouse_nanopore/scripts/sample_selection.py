"""Which samples of the manifest the validation runs.

All the artefact samples (barcodes where the sheet lists only K
isolates), and a few controls (I isolates) sequenced
in the same runs as artefact samples, so that they share the conditions
of the artefacts: one control per run (its lowest barcode), from runs
spread evenly over the dates. The controls of EXTRA_CONTROLS are
analysed as well, whether or not their run holds an artefact sample. A
barcode with both K and I isolates in the sheet has no single expected
call and is not run.
"""

import numpy as np
import pandas as pd

N_CONTROLS = 10

# Controls analysed besides the even spread over the runs, to widen the
# control set. Three of them come from runs which hold no artefact
# sample, so they do not share the conditions of an artefact sample of
# the same run; they still show whether flucut leaves a correct sample
# correct (the selection column of the manifest says which is which).
EXTRA_CONTROLS = (
    "20230419_Influenza_Run_07_porechop/barcode33",
    "20240503_Influenza_Run_09_R10/barcode08",
    "20240625_Influenza_Run_15_R10/barcode80",
    "20240625_Influenza_Run_15_R10/barcode89",
)


def select_samples(manifest: pd.DataFrame, n_controls: int = N_CONTROLS
                   ) -> pd.DataFrame:
    """The manifest with the columns 'selected' (yes/no) and 'selection'
    (why a sample is run, or not)."""
    out = manifest.copy()
    roles = out.groupby("sample_id")["role"].agg(set)
    artefact = {s for s, r in roles.items() if r == {"artefact"}}
    mixed = {s for s, r in roles.items() if {"artefact", "control"} <= r}
    controls = {s for s, r in roles.items() if r == {"control"}}
    runs_k = sorted({s.split("/")[0] for s in artefact})
    by_run = {}
    for sid in sorted(controls):
        run = sid.split("/")[0]
        if run in runs_k:
            by_run.setdefault(run, sid)    # the lowest barcode of the run
    runs = sorted(by_run)                  # run folders start with the date
    if len(runs) > n_controls:
        idx = np.unique(np.round(np.linspace(0, len(runs) - 1, n_controls))
                        .astype(int))
        runs = [runs[i] for i in idx]
    chosen = {by_run[r] for r in runs} | (set(EXTRA_CONTROLS) & controls)

    def why(sid: str) -> tuple[str, str]:
        if sid in artefact:
            return "yes", "artefact sample"
        if sid in mixed:
            return "no", "K and I isolates on one barcode"
        if sid in chosen:
            where = "with" if sid.split("/")[0] in runs_k else "without"
            return "yes", f"control from a run {where} artefact samples"
        return "no", "control not selected"
    sel = out.sample_id.map(why)
    out["selected"] = [s[0] for s in sel]
    out["selection"] = [s[1] for s in sel]
    return out
