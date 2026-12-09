# Checks

Written by the build (`code/build_all.sh`); each must pass before a release.

| File | Written by | What it shows |
|---|---|---|
| `check_against_paper.txt`, `check_against_paper.tsv` | `code/04_check_against_paper.R` | The vendored estimators are the study's own code (byte-identical file; identical functions to the frozen `08_inference.R` and `08d_fit_audit.R`), and the atlas reproduces the study's frozen result tables: primary H1-H3, sensitivity analyses S1-S7, all published-marker rows, the fit audit and the view sizes; every comparison with its difference |
| `verify_site.txt` | `code/07_verify_site.py` | Every value the app can display (gene shards, genome-wide files, signatures, cohorts, identity tables, counts, FDR tallies) equals the data layer; manifest hashes match; the app's own text contains no result numbers |

`code/00_check_inputs.py` prints its result to the build log rather than to a file: the study's
pinned inputs, before and after the build.
