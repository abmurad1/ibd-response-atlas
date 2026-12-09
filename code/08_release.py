"""Release-day helper. Local only: it never pushes, uploads or deposits anything.

  --status  (default) the release fields of config/release.tsv, which are still empty or malformed,
            and the placeholders left in the public files
  --apply   fill README.md, CITATION.cff and deploy/huggingface/README.md from config/release.tsv,
            then rebuild the app data (code/06_site_data.py), refresh site/downloads and re-verify
            (code/07_verify_site.py); refuses while a required field is empty or malformed
  --check   exit non-zero if a required field is empty or malformed, a placeholder remains, or a
            filled value is missing from its named place in a public file or the app data; run it
            last, before anything is pushed
The companion study is cited by its status (study_status): "submitted" (manuscript submitted, with
its Zenodo deposit), "preprint" (needs study_preprint_server and study_preprint_doi) or "published"
(needs study_journal and study_article_doi). Re-run --apply when the status changes.
Run: .venv/bin/python -I code/08_release.py [--status|--apply|--check]
"""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VER = (ROOT / "config" / "VERSION").read_text().strip()
REQUIRED = ["release_date", "study_title", "study_status", "study_zenodo_doi", "study_zenodo_title",
            "zenodo_doi", "repository_url", "site_url"]
BY_STATUS = {"submitted": [], "preprint": ["study_preprint_server", "study_preprint_doi"],
             "published": ["study_journal", "study_article_doi"]}
OPTIONAL = ["study_preprint_server", "study_preprint_doi", "study_journal", "study_article_doi", "hf_space_url"]
PLACEHOLDER = "added at release"
DOI = re.compile(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$")
AUTHOR = {"given": "Abdullah Bin", "family": "Murad", "orcid": "https://orcid.org/0009-0000-0981-4519",
          "affiliation": "Department of Chemical Engineering, Northeastern University, Boston, MA, USA"}


def fields():
    t = pd.read_csv(ROOT / "config" / "release.tsv", sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(t.key, t.value.str.strip()))


def required(f):
    return REQUIRED + BY_STATUS.get(f.get("study_status", ""), [])


def problems(f):
    out = [f"{k}: empty" for k in required(f) if not f.get(k)]
    if f.get("study_status") and f["study_status"] not in BY_STATUS:
        out.append("study_status: write submitted, preprint or published")
    if f.get("release_date") and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", f["release_date"]):
        out.append("release_date: not YYYY-MM-DD")
    if f.get("study_preprint_server") and f["study_preprint_server"] not in ("bioRxiv", "medRxiv"):
        out.append("study_preprint_server: write bioRxiv or medRxiv")
    for k in ("study_zenodo_doi", "study_preprint_doi", "study_article_doi", "zenodo_doi"):
        if f.get(k) and not DOI.match(f[k]):
            out.append(f"{k}: not a DOI (write it as 10.xxxx/..., without https://doi.org/)")
    for k in ("repository_url", "site_url", "hf_space_url"):
        if f.get(k) and not f[k].startswith("https://"):
            out.append(f"{k}: must start with https://")
    return out


def study_citation(f):
    """Plain-text citation of the companion study for README and the mirror card (the app builds
    the same text in site/app.js studyCitation())."""
    st = f.get("study_status")
    if st == "preprint":
        head = f"Murad AB. {f['study_title']}. {f['study_preprint_server']}. https://doi.org/{f['study_preprint_doi']}"
    elif st == "published":
        head = f"Murad AB. {f['study_title']}. {f['study_journal']}. https://doi.org/{f['study_article_doi']}"
    else:
        head = f"Murad AB. {f['study_title']}. Manuscript submitted"
    return f"{head}. Analysis code, frozen plans and results: Zenodo. https://doi.org/{f['study_zenodo_doi']}"


def study_items(f):
    """What the study citation must contain wherever it appears."""
    items = [f["study_title"], f"doi.org/{f['study_zenodo_doi']}"]
    if f.get("study_status") == "preprint":
        items += [f["study_preprint_server"], f"doi.org/{f['study_preprint_doi']}"]
    elif f.get("study_status") == "published":
        items += [f["study_journal"], f"doi.org/{f['study_article_doi']}"]
    else:
        items += ["Manuscript submitted"]
    return items


def public_files():
    return [ROOT / "README.md", ROOT / "CITATION.cff", ROOT / "deploy" / "huggingface" / "README.md"]


def readme_block(readme, name):
    m = re.search(rf"<!-- release:{name} -->\n(.*?)\n<!-- /release:{name} -->", readme, re.S)
    return m.group(1) if m else ""


def leftovers(f):
    out = [f"{p.relative_to(ROOT)}: placeholder or missing DOI" for p in public_files()
           if PLACEHOLDER in p.read_text() or (p.name == "CITATION.cff" and "\ndoi:" not in p.read_text())]
    meta = ROOT / "site" / "data" / VER / "meta.json"
    rel = json.loads(meta.read_text()).get("release", {}) if meta.exists() else {}
    out += [f"site/data/{VER}/meta.json: release.{k} differs from config/release.tsv (rerun code/06_site_data.py)"
            for k in REQUIRED + OPTIONAL if rel.get(k, "") != f.get(k, "")]
    vj = ROOT / "site" / "data" / "VERSION.json"
    if not vj.exists() or json.loads(vj.read_text()).get("version") != VER:
        out.append("site/data/VERSION.json does not name config/VERSION")
    if problems(f):
        return out
    # filled values must sit in their named places, not merely somewhere in the file
    readme, cff = (ROOT / "README.md").read_text(), (ROOT / "CITATION.cff").read_text()
    hf = (ROOT / "deploy" / "huggingface" / "README.md").read_text()
    sb, ab = readme_block(readme, "study"), readme_block(readme, "atlas")
    out += [f"README study block: missing {x}" for x in study_items(f) if x not in sb]
    out += [f"README atlas block: missing {x}" for x in (f"doi.org/{f['zenodo_doi']}", f["site_url"], f["repository_url"]) if x not in ab]
    if f"doi.org/{f['zenodo_doi']}" in sb or f"doi.org/{f['study_zenodo_doi']}" in ab:
        out.append("README: DOIs swapped between the study and atlas blocks")
    top = re.search(r'^doi: "([^"]+)"', cff, re.M)
    if not top or top.group(1) != f["zenodo_doi"]:
        out.append("CITATION.cff: top-level doi is not zenodo_doi")
    ref_dois = re.findall(r'^\s+doi: "([^"]+)"', cff, re.M)
    for k in ["study_zenodo_doi"] + [k for k in ("study_preprint_doi", "study_article_doi") if k in required(f)]:
        if f[k] not in ref_dois:
            out.append(f"CITATION.cff: no reference carries {k}")
    for k, pat in (("release_date", r'^date-released: "([^"]+)"'), ("repository_url", r'^repository-code: "([^"]+)"'),
                   ("site_url", r'^url: "([^"]+)"')):
        m = re.search(pat, cff, re.M)
        if not m or m.group(1) != f[k]:
            out.append(f"CITATION.cff: {k} differs from config/release.tsv")
    for x in [f"doi.org/{f['zenodo_doi']}", f["site_url"], f["repository_url"]] + study_items(f):
        if x not in hf:
            out.append(f"deploy/huggingface/README.md: missing {x}")
    return out


def block(text, name, body):
    pat = re.compile(rf"(<!-- release:{name} -->\n).*?(\n<!-- /release:{name} -->)", re.S)
    if not pat.search(text):
        raise SystemExit(f"README.md lacks the release:{name} block")
    return pat.sub(lambda m: m.group(1) + body + m.group(2), text)


def apply(f):
    year = f["release_date"][:4]
    v = VER.lstrip("v")
    readme = (ROOT / "README.md").read_text()
    readme = block(readme, "study", f"Companion study: {study_citation(f)}")
    links = f"Site: {f['site_url']} · Source: {f['repository_url']}" + (f" · Mirror: {f['hf_space_url']}" if f.get("hf_space_url") else "")
    readme = block(readme, "atlas", f"Cite the atlas as: Murad AB. IBD Response Atlas, {VER}. Zenodo; {year}. "
                                    f"https://doi.org/{f['zenodo_doi']}\n\n{links}")
    (ROOT / "README.md").write_text(readme)
    a = AUTHOR
    who = f'''      - given-names: "{a['given']}"
        family-names: "{a['family']}"
        orcid: "{a['orcid']}"'''
    st = f["study_status"]
    if st == "submitted":
        study_ref = f'''  - type: unpublished
    title: "{f['study_title']}"
    authors:
{who}
    notes: "Manuscript submitted"'''
    elif st == "preprint":
        study_ref = f'''  - type: article
    title: "{f['study_title']}"
    authors:
{who}
    doi: "{f['study_preprint_doi']}"
    notes: "{f['study_preprint_server']} preprint"'''
    else:
        study_ref = f'''  - type: article
    title: "{f['study_title']}"
    authors:
{who}
    journal: "{f['study_journal']}"
    doi: "{f['study_article_doi']}"'''
    cff = f'''cff-version: 1.2.0
message: "If you use the IBD Response Atlas, please cite the version you used, the companion study, and the original GEO series."
title: "IBD Response Atlas: gene and signature associations with response to biologic therapy in ulcerative colitis, adjusted for inflammation, with placebo-arm interactions"
type: software
version: "{v}"
date-released: "{f['release_date']}"
doi: "{f['zenodo_doi']}"
license: MIT
repository-code: "{f['repository_url']}"
url: "{f['site_url']}"
authors:
  - given-names: "{a['given']}"
    family-names: "{a['family']}"
    orcid: "{a['orcid']}"
    affiliation: "{a['affiliation']}"
keywords:
  - inflammatory bowel disease
  - ulcerative colitis
  - biologic therapy
  - treatment response
  - transcriptomics
  - placebo-controlled trials
  - data reuse
references:
{study_ref}
  - type: software
    title: "{f['study_zenodo_title']}"
    authors:
{who}
    doi: "{f['study_zenodo_doi']}"
'''
    (ROOT / "CITATION.cff").write_text(cff)
    hf = (ROOT / "deploy" / "huggingface" / "README.md").read_text()
    front, _, _ = hf.partition("\n# IBD Response Atlas")
    (ROOT / "deploy" / "huggingface" / "README.md").write_text(front + f"""
# IBD Response Atlas

Static, client-side atlas of gene and signature associations with response to anti-TNF,
vedolizumab and ustekinumab in ulcerative colitis, from uniformly reprocessed public GEO trial
cohorts, adjusted for a molecular inflammation score, with placebo-arm interactions and a
cohort-independence audit. No server code, no cookies, no analytics.

- Main site: {f['site_url']}
- Source, rebuild scripts and data layer: {f['repository_url']}
- Cite the atlas: Murad AB. IBD Response Atlas, {VER}. Zenodo; {year}. https://doi.org/{f['zenodo_doi']}
- Companion study: {study_citation(f)}

Code: MIT. Data: CC BY 4.0.
""")
    py = [str(ROOT / ".venv" / "bin" / "python"), "-I"]
    subprocess.run(py + [str(ROOT / "code" / "06_site_data.py")], check=True)
    dl = ROOT / "site" / "downloads" / VER
    if dl.exists():
        shutil.rmtree(dl)
    shutil.copytree(ROOT / "data" / VER, dl)
    subprocess.run(py + [str(ROOT / "code" / "07_verify_site.py")], check=True)


mode = sys.argv[1] if len(sys.argv) > 1 else "--status"
f = fields()
p = problems(f)
if mode == "--status":
    for k in REQUIRED + OPTIONAL:
        print(f"{k:22} {f.get(k) or '(empty)'}")
    print("\nto fill or fix:" if p else "\nall required fields filled")
    for x in p:
        print("  " + x)
    lo = leftovers(f)
    print("placeholders or mismatches left:" if lo else "no placeholders left")
    for x in lo:
        print("  " + x)
elif mode == "--apply":
    if p:
        sys.exit("not applied; fill config/release.tsv first:\n  " + "\n  ".join(p))
    apply(f)
    print("applied; now run: .venv/bin/python -I code/08_release.py --check")
elif mode == "--check":
    bad = p + leftovers(f)
    if bad:
        sys.exit("release check FAILED:\n  " + "\n  ".join(bad))
    print("release check passed")
else:
    sys.exit(__doc__)
