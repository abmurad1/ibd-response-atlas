"""Atlas step 0 (run first and last by build_all.sh): are the study's inputs the pinned ones?

- every file in config/inputs_sha256.tsv must have its pinned SHA-256 in STUDY_DIR
- every pinned file tracked by the study's git must also equal its content at the pinned study
  commit (config/study_pin.tsv), so a later study commit that changes an input stops the build
  until the atlas version is raised deliberately
Prints the study's current HEAD for the record. Exits non-zero on any mismatch.
Run: .venv/bin/python -I code/00_check_inputs.py
"""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
STUDY = Path(os.environ.get("STUDY_DIR", Path.home() / "claude-projects" / "ibd-biologic-response"))
pin = pd.read_csv(ROOT / "config" / "inputs_sha256.tsv", sep="\t", dtype=str)
commit = dict(pd.read_csv(ROOT / "config" / "study_pin.tsv", sep="\t", dtype=str).values)["study_commit"]


def git(*a):
    return subprocess.run(["git", "-C", str(STUDY), *a], capture_output=True)


bad = []
for r in pin.itertuples():
    p = STUDY / r.input
    if not p.exists():
        bad.append(f"missing: {r.input}")
        continue
    if hashlib.sha256(p.read_bytes()).hexdigest() != r.sha256:
        bad.append(f"changed: {r.input}")
    if r.tracked_in_study_git == "True":
        blob = git("show", f"{commit}:{r.input}")
        if blob.returncode != 0 or hashlib.sha256(blob.stdout).hexdigest() != r.sha256:
            bad.append(f"differs from study commit {commit[:7]}: {r.input}")
head = git("rev-parse", "HEAD").stdout.decode().strip()
print(f"study HEAD {head[:12]}; pinned commit {commit[:12]}; {len(pin)} pinned inputs "
      f"({int((pin.tracked_in_study_git == 'True').sum())} tracked by git)")
if bad:
    print("\n".join(bad))
    sys.exit(f"{len(bad)} input problems")
print("all inputs match their pins")
