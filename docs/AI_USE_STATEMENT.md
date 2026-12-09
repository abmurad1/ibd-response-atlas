# AI use statement

The IBD Response Atlas was built by Abdullah Bin Murad (sole author) with Claude (Anthropic, Claude
Code, model Claude Opus 5.5) as an AI research and software assistant. This file records what the
assistant did and which human decisions gated it; the author reviews it before release.

## What the assistant did

| Date | Work done by the assistant | Human checkpoint |
|---|---|---|
| 2026-12-06 | Searched for prior resources (PubMed, the web, bioRxiv) before writing any code and recorded what the atlas adds (`notes/prior_art.md`) | The author asked for a citable companion resource to his study; the brief set the rules: public data only, outputs of the study used read-only, no deployment or publication by the assistant |
| 2026-12-06 | Wrote the build scripts (`code/`); built the data layer from the study's outputs; ran the association models with the study's frozen estimator code, copied unchanged; wrote and ran the reproducibility checks (`checks/`) | The models are the author's frozen study code (`code/vendor/`), not chosen by the assistant; the atlas reproduces the study's result tables, and every comparison is listed in `checks/check_against_paper.tsv` |
| 2026-12-06 | Wrote the static web app (`site/`) and checked it in a browser | The author reviews the site before release |
| 2026-12-06 to 07 | Verified every cited reference against PubMed or Crossref; with two subagents (Claude), checked journal charges and policies on publishers' pages; wrote documentation and the release scripts | The author chooses the venue and the licenses and approves the release |

## What the assistant did not do

- It did not change the companion study's data, analysis plan or results.
- It did not create accounts, push code, deploy the site, deposit data, post a preprint or submit
  anything. The author performs every public step himself.
- It did not access controlled-access data; all inputs derive from public GEO series.
