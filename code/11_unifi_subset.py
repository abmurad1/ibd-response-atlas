"""UNIFI's public data against the trial, and the note the site and the README show about it.

GSE206285 holds a subset of the UNIFI induction trial whose week-8 response rates do not match the trial's.
Reads   config/unifi_trial_week8.tsv    counts posted for NCT02407236 on ClinicalTrials.gov (read 29 December 2026)
        data/<version>/samples.tsv      the labels deposited with GSE206285, as the atlas uses them
Writes  results/resource/unifi_subset.tsv   trial and deposit, by outcome and arm
        results/resource/unifi_note.tsv     the note, with its sources; shown by site/app.js from resource.json
        README.md                           the same note, between the note:unifi markers
Run after code/10_resource_analyses.py and before code/06_site_data.py; code/07_verify_site.py checks the copies.
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
OUT = ROOT / "results" / "resource"
REGISTRY = "NCT02407236"
REFERENCE = "Li K, et al. United European Gastroenterol J 2019;7(8 Suppl):316 (abstract P0331)"
REFERENCE_DOI = "10.1177/2050640619854671"


def subset_table():
    t = pd.read_csv(ROOT / "config" / "unifi_trial_week8.tsv", sep="\t")
    t["arm"] = t.arm.str.split().str[0]                       # both ustekinumab doses together, as deposited
    t = t.groupby(["outcome", "arm"], sort=False)[["responders", "patients"]].sum()
    s = pd.read_csv(ROOT / "data" / VER / "samples.tsv", sep="\t", dtype=str, keep_default_na=False)
    s = s[s.series == "GSE206285"]
    rows = []
    for (outcome, arm), r in t.iterrows():
        lab = s[s.drug == arm]["response" if outcome == "remission" else "alt_response"]
        lab = lab[lab != ""].astype(float)
        rows.append({"outcome": outcome, "arm": arm, "trial_responders": r.responders, "trial_patients": r.patients,
                     "trial_percent": f"{100 * r.responders / r.patients:.1f}", "deposit_responders": int(lab.sum()),
                     "deposit_patients": len(lab), "deposit_percent": f"{100 * lab.mean():.1f}"})
    return pd.DataFrame(rows), len(s)


def note(t, deposited):
    p = {(r.outcome, r.arm): (r.deposit_percent, r.trial_percent) for r in t.itertuples()}
    ru, rp, hu, hp = (p[k] for k in (("remission", "ustekinumab"), ("remission", "placebo"),
                                     ("mucosal healing", "ustekinumab"), ("mucosal healing", "placebo")))
    trial = int(t[t.outcome == "remission"].trial_patients.sum())
    return (f"UNIFI (GSE206285) is a subset: {deposited} of the trial's {trial} randomized patients. Their response rates do "
            f"not match the full trial. Remission was {ru[0]}% with ustekinumab and {rp[0]}% with placebo in the deposit, "
            f"against {ru[1]}% and {rp[1]}% in the trial. The gap is clearer for mucosal healing: {hu[0]}% and {hp[0]}%, "
            f"against {hu[1]}% and {hp[1]}%. The sponsor described the biopsy samples as coming from about the first 60% of "
            "patients, with equal representation of prior biologic failure. The pattern also fits a choice related to week-8 "
            "healing; that is an inference. The UNIFI placebo and interaction rows, and the pooled placebo row that uses "
            "them, are exploratory and describe the deposited patients. They do not estimate the effect of ustekinumab.")


def readme_block(text):
    return (f"<!-- note:unifi -->\n**Read this before using UNIFI's placebo or interaction rows.** {text}\n\n"
            f"Sources: [{REGISTRY}](https://clinicaltrials.gov/study/{REGISTRY}?tab=results); {REFERENCE}, "
            f"[doi:{REFERENCE_DOI}](https://doi.org/{REFERENCE_DOI}). Note added 29 December 2026.\n<!-- /note:unifi -->")


if __name__ == "__main__":
    tab, n = subset_table()
    tab.to_csv(OUT / "unifi_subset.tsv", sep="\t", index=False)
    text = note(tab, n)
    pd.DataFrame([{"text": text, "registry": REGISTRY, "reference": REFERENCE, "reference_doi": REFERENCE_DOI,
                   "added": "2026-12-29"}]).to_csv(OUT / "unifi_note.tsv", sep="\t", index=False)
    r = ROOT / "README.md"
    new, k = re.subn(r"<!-- note:unifi -->.*?<!-- /note:unifi -->", lambda m: readme_block(text), r.read_text(), flags=re.S)
    assert k == 1, "README.md must hold one note:unifi block"
    r.write_text(new)
    print(tab.to_string(index=False)); print(text)
