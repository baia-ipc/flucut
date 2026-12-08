"""Process the samples of a dataset, several at a time.

Each sample's steps (steps.py) run in order; a step whose finished
output exists is never run again, so a run can be stopped and started
again at any time, and a failed sample does not stop the others.
Runners on several machines can share the samples of one output
directory: each locks a sample before processing it (locks.py). flucut
runs first on every sample (it is fast and gives the number of reads),
then the other steps, the largest samples first.
"""

import os
import sys
import threading
import time
from collections import deque

from loguru import logger

from sample_runner.locks import FREE, HOST, claim, local_steps, release
from sample_runner.flucut_build import require_built
from sample_runner.settings import load_settings
from sample_runner.steps import (Sample, step_names, steps_to_do,
                                 write_irma_config)

_print = threading.Lock()


def sample_size(row: dict) -> int:
    """Bytes of the raw reads of a sample (to start the largest first)."""
    path = row["reads_1"]
    if os.path.isdir(path):
        return sum(os.path.getsize(os.path.join(path, f))
                   for f in os.listdir(path))
    return os.path.getsize(path) if os.path.exists(path) else 0


FIRST_STEPS = ("raw_reads", "flucut")


def process(sample: Sample, counter: dict, total: int,
            first: bool = False, only: tuple = ()) -> bool:
    """Run the steps of a sample that are not done; False if one failed
    (the following steps of the sample are then not run). <first>: only
    the first steps (FIRST_STEPS), run on all samples before the others
    so that the number of reads of each is known early. <only>: run
    only these steps (the raw reads are then kept for the others)."""
    todo = steps_to_do(sample, only)
    if first:    # (nothing, if flucut is done)
        todo = [s for s in todo if s.name in FIRST_STEPS] \
            if any(s.name == "flucut" for s in todo) else []
    for step in todo:
        source = step.recover(step.output) if step.recover else ""
        if source and step.done():
            logger.info(f"{sample.sid}: {step.name} taken from {source}, "
                        f"a finished run left there")
            continue
        logger.info(f"{sample.sid}: {step.name} started")
        if not step.run():
            logger.error(f"{sample.sid}: {step.name} FAILED, see "
                         f"{step.log}")
            ok = False
            break
        logger.info(f"{sample.sid}: {step.name} done")
    else:
        ok = True
        if first:
            return True
        if not only:
            sample.remove_raw_reads()
    with _print:
        counter["done"] += 1
        logger.info(f"{counter['done']} of {total} samples "
                    f"{'finished' if ok else 'stopped by a failure'}: "
                    f"{sample.sid}")
    return ok


def chosen_samples(settings, only: list[str], outdir: str) -> list:
    """The samples to process, the largest first."""
    rows = settings.dataset.samples
    if only:
        unknown = sorted(set(only) - {r["sample"] for r in rows})
        if unknown:
            sys.exit(f"not samples of the dataset: {', '.join(unknown)}")
        rows = [r for r in rows if r["sample"] in only]
    rows = sorted(rows, key=sample_size, reverse=True)
    return [Sample(r, settings, outdir) for r in rows]


def dry_run(samples: list, only: tuple = ()) -> None:
    n = 0
    for s in samples:
        todo = [st.name for st in steps_to_do(s, only)]
        n += len(todo)
        print(f"{s.sid}\t{', '.join(todo) or 'done'}")
    print(f"{len(samples)} samples, {n} steps to do")


def run_samples(dataset: str, outdir: str, jobs: int, only: list[str],
                dry: bool, steps: tuple = (), nice: bool = True) -> None:
    """<steps>: only these steps of each sample; <nice>: False keeps the
    priority (for a timing, which a niced run would distort)."""
    settings = load_settings(dataset)
    names = step_names(settings)
    unknown = sorted(set(steps) - set(names))
    if unknown:
        sys.exit(f"no step {', '.join(unknown)} (steps: "
                 f"{', '.join(names)})")
    require_built(settings.flucut, settings.dataset)
    # the steps run in the directory holding <outdir>, the programs of
    # the environment of this Python first in PATH
    outdir = os.path.abspath(outdir)
    os.makedirs(os.path.dirname(outdir), exist_ok=True)
    os.chdir(os.path.dirname(outdir))
    outdir = os.path.basename(outdir)
    os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep \
        + os.environ.get("PATH", "")
    samples = chosen_samples(settings, only, outdir)
    if dry:
        dry_run(samples, steps)
        return
    write_irma_config(outdir, settings)
    if nice:
        os.nice(19)    # the machine is shared: the lowest priority
    counter = {"done": 0}
    outcome = share_samples(samples, jobs, outdir, counter, steps)
    failed = [sid for sid, ok in outcome.items() if ok is False]
    logger.info(f"batch finished on {HOST}: "
                f"{sum(ok is True for ok in outcome.values())} samples "
                f"complete, {len(failed)} failed"
                + (f"; failed: {', '.join(failed)}" if failed else ""))


WAIT_SECONDS = 60


def share_samples(samples: list, jobs: int, results: str, counter: dict,
                  only: tuple = ()) -> dict:
    """Process the samples with <jobs> workers, each taking the next
    sample it can lock: first flucut on every sample (FIRST_STEPS), then
    the other steps. In the first round, a sample locked by another
    runner is left to it. In the second, a sample which is locked (by
    another runner, perhaps only for its flucut) or waits for a step
    still running is tried again later: it is never left undone. Returns
    sample id -> True (complete) or False (failed)."""
    queue = deque([(s, True) for s in samples] + [(s, False)
                                                  for s in samples])
    guard = threading.Lock()
    outcome, waiting = {}, set()
    active = [0]    # workers processing a sample

    def worker():
        while True:
            # the steps left running by stopped runners of this machine
            # take worker places, so that the machine is not overloaded
            while True:
                with guard:
                    if active[0] + local_steps(results) < jobs:
                        active[0] += 1
                        break
                time.sleep(WAIT_SECONDS)
            try:
                if not step_once():
                    return
            finally:
                with guard:
                    active[0] -= 1

    def step_once() -> bool:
        """Take one sample from the queue; False when it is empty."""
        while True:
            with guard:
                if not queue:
                    return False
                sample, first = queue.popleft()
                if outcome.get(sample.sid) is not None and not first:
                    continue    # failed in the first steps
            state = claim(results, sample.sid)
            if state == FREE:
                try:
                    ok = process(sample, counter, len(samples), first,
                                 only)
                    if not first or not ok:
                        outcome[sample.sid] = ok
                finally:
                    release(results, sample.sid)
            elif first:
                continue    # its flucut comes with its other steps
            else:    # locked, or a step of it is still running: later
                with guard:
                    queue.append((sample, first))
                    waiting.add(sample.sid)
                    # only samples locked or waiting left: pause
                    pause = all(q.sid in waiting for q, _ in queue)
                if pause:
                    time.sleep(WAIT_SECONDS)
                continue
            with guard:
                waiting.discard(sample.sid)
            return True

    threads = [threading.Thread(target=worker) for _ in range(jobs)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    return outcome
