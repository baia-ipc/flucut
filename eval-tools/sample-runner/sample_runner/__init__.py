"""sample-runner: flucut, IRMA before and after flucut and the
evaluation packages over the samples of a dataset file.

Each sample is processed step by step into <output-dir>/<sample>/; a
step whose finished output exists is not run again, so a run resumes
where it left off, and runners on several machines share the samples.
The per-sample outputs are collected into tables over the samples.
"""

__version__ = "0.1"
