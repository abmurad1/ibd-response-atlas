# Prior art: what exists, and what the atlas adds

Checked 6 December 2026, before any atlas code was written. Every PMID and DOI below was read from
PubMed metadata retrieved through the PubMed connector on this date (one exception, marked). Full
texts were read where a claim depends on methods (IBDTransDB, via PubMed Central PMC10986744).

## Verdict

**Stop rule not triggered.** No resource found provides the combination the atlas is built
around: inflammation-adjusted per-gene and per-signature effects with intervals, by drug class;
treatment-by-marker interactions in randomized placebo-controlled trials; and downloadable
identity evidence (array, profile and person level) with label provenance. The closest resource,
IBDTransDB, shares several features (gene and gene-list look-up across curated responder
comparisons, including infliximab and vedolizumab datasets) and differs on that combination. The
atlas paper must say so plainly and cite it. (Wording narrowed on 7 Dec 2026 after the Codex review.)

## Searches run

| Route | Query (abridged) | Hits screened |
|---|---|---|
| PubMed | (IBD OR UC) AND (database[ti] OR atlas[ti] OR web server OR web tool OR online tool OR portal) AND (infliximab OR biologic OR anti-TNF OR response) | 40 of 379, by relevance |
| PubMed | (infliximab OR vedolizumab OR ustekinumab OR anti-TNF) AND (transcriptome OR gene expression) AND (web application OR online platform OR interactive OR shiny OR web-based) | 6 of 6 |
| PubMed | (UC OR Crohn) AND (infliximab OR vedolizumab OR ustekinumab) AND response AND (Shiny OR web application OR online tool OR web server OR interactive database) | 0 |
| PubMed | IBDome; Massimino TaMMA; doppelgangR; Gemma curation; ROC plotter / TIGER; MixupMapper; Gene Expression Barcode; treatment-by-biomarker interaction | targeted |
| Web (extended) | IBD biologic-response transcriptomic atlas / portal / web application, 2025-2026 | 2 searches |
| bioRxiv API | 10.64898/2026.04.22.719865 (the one 2026 preprint the web search surfaced) | 1 |
| Gemma documentation | https://pavlidislab.github.io/Gemma/curation.html, read in the browser | 1 page |

## Closest resources

| Resource | What it is (from its own text) | What it lacks relative to the atlas |
|---|---|---|
| **IBDTransDB** (Avram et al. 2024, *Database* baae026; PMID 38564306; doi 10.1093/database/baae026) | AbbVie Shiny app: 34 bulk IBD datasets (2,932 samples), 122 precomputed limma comparisons, curated metadata with a 35-keyword query (disease, treatment, timepoint, tissue, cell type); a Signature Viewer scores a user gene list per sample; IBDCompare shows a gene's significance across comparisons (e.g. non-responder vs responder at baseline in all infliximab datasets); IBDIntegrate combines one-sided p-values (poolr); cell deconvolution. Its case studies cover infliximab and two vedolizumab datasets. | Microarray matrices are "quality controlled and normalized by the authors of the respective original publications" (RNA-seq through GREIN), not reprocessed from raw files. Comparisons are unadjusted differential expression; no adjustment for inflammation, no placebo arms used as comparators, no treatment-by-marker interaction, no effect-size pooling with intervals (meta p-values only). The paper describes no check for samples or patients shared between datasets, and no label provenance. |
| **IBD TaMMA** (Massimino et al. 2021, *Nat Comput Sci*; PMID 38217242; doi 10.1038/s43588-021-00114-y) | Interactive survey of publicly available IBD RNA-sequencing datasets, transcriptome and metatranscriptome. | RNA-seq only, so none of the trial microarray series is in scope; not organized around treatment response. |
| **IBDome** (Plattner et al. 2026, *Gastroenterology*; PMID 42269946; doi 10.1053/j.gastro.2026.05.023) | New multicohort, multiomic resource: 1,002 IBD and control patients; exome, RNA-seq, serum proteomics, histopathology images. | A new cohort with disease-activity and diagnosis models; its abstract describes no treatment-response or placebo-controlled analysis. |
| **Anti-TNF single-cell atlas** (Thomas et al. 2024, *Nat Immunol*; PMID 39438660; doi 10.1038/s41590-024-01994-8) | ~1 million single-cell transcriptomes from 216 biopsies of 41 subjects before and after adalimumab. | Single drug, no placebo, single-cell modality. Complementary: it is cited by the study paper. |
| **Gemma** (Lim et al. 2021, *Database* baab006; PMID 33599246; doi 10.1093/database/baab006) | Reprocesses and curates >10,000 public transcriptomic datasets, with differential expression. Its curation page states that a GSM can appear in only one Gemma experiment; samples already loaded are removed at import. | Generic, not organized by treatment response. Its automatic de-duplication works on GSM accessions, which catches GSE14580 vs GSE16879 (shared GSM records) but not GSE12251 vs GSE23597 (byte-identical CEL files under different GSM accessions) or the GSE73661 re-profiling on another platform; Lim et al. note that re-submissions under new accessions are caught only by manual curation, which they have done in some cases. |
| **doppelgangR** (Waldron et al. 2016, *JNCI*; PMID 27381624; doi 10.1093/jnci/djw146) | Bioconductor method for finding duplicate expression profiles in public databases, including across microarray technologies and between microarray and RNA-seq. | A method, not a resource of flags; tuned for duplicate specimens. The atlas ships its audit results as data and adds a person-level match (same patient, different array generation and biopsy time) validated by split-half re-identification. Cross-technology duplicate matching itself is **not** new and must be credited to doppelgangR. |
| **Sakaram et al. 2021** (*Diagnostics*; PMID 34679598; doi 10.3390/diagnostics11101902) | Anti-TNF response signature paper that reported GSE12251 within GSE23597 and GSE14580 within GSE16879. | Those two overlaps are **not** new and are credited to this paper. Only the GSE73661 cross-platform re-profiling of the Leuven patients is new, to our knowledge (study paper, D18). |
| **Piernik et al. 2026** (bioRxiv doi 10.64898/2026.04.22.719865; published as doi 10.1038/s41598-026-71570-7 according to the bioRxiv API, not checked in Crossref) | Random-effects meta-analysis of 14 UC microarray datasets, disease vs control. | Not about treatment response; not a resource. |

## Related analyses of the same public cohorts (not resources)

- **Gaujoux et al. 2019** (*Gut*; PMID 29618496; doi 10.1136/gutjnl-2017-315494): cell-centred
  meta-analysis of public anti-TNF biopsy cohorts (its Table 1: GSE14580 and GSE12251 in UC, the
  Crohn's-colon subset of GSE16879); proposed TREM-1 and CCR2-CCL7 axes and plasma cells. As used
  there, the three sets do not share patients (GSE14580 is the UC part of GSE16879; GSE12251 is
  separate from GSE14580). An analysis, not a queryable resource; no placebo arms or adjustment.
- **Single-gene markers the atlas lets users re-examine**, verified: OSM (West et al. 2017,
  PMID 28368383), IL13RA2 in Crohn's disease (Verstockt et al. 2019, *Aliment Pharmacol Ther*,
  PMID 30663072), TREM1 in blood and mucosa (Verstockt et al. 2019, *EBioMedicine*, PMID 30685385).

## Analogous resources in oncology (precedent for the format)

- **ROCplot.org** (Fekete & Győrffy 2019, *Int J Cancer*; PMID 31020993; doi 10.1002/ijc.32369):
  validates predictive biomarkers of breast cancer therapy across transcriptomic cohorts.
- **TIGER** (Chen et al. 2023, *Genomics Proteomics Bioinformatics*; PMID 36049666;
  doi 10.1016/j.gpb.2022.08.004): web portal of tumor immunotherapy gene-expression cohorts.

Both show that gene-lookup resources for treatment response are cited and used; neither covers
IBD, and neither separates prognostic from predictive signal with placebo arms.

## Methods context the atlas relies on

- **Predictive vs prognostic** (Ballman 2015, *J Clin Oncol*; PMID 26392104;
  doi 10.1200/JCO.2015.63.3651): a predictive marker needs a treatment-by-marker interaction in a
  randomized comparison; association within a treated arm alone cannot separate it from prognosis.
  This is why the atlas reports interactions only where a placebo arm exists.
- **Terminology clash to avoid.** "Gene Expression Barcode" names a different resource
  (McCall et al. 2011, *Nucleic Acids Res*; PMID 21177656; doi 10.1093/nar/gkq1259): absolute
  expressed/unexpressed calls. The atlas calls its method a **person-stable gene panel** in
  text, to avoid confusion.
- **Genotype-based identity checks** such as MixupMapper (Westra et al. 2011, *Bioinformatics*;
  PMID 21653519; doi 10.1093/bioinformatics/btr323) need genotype data, which these public
  series do not have; this is the gap the expression-only person match fills.

## What the atlas adds (the claims the resource paper may make)

The novelty claim is the combination below, not any single element: gene look-up across responder
comparisons exists (IBDTransDB), duplicate detection exists (doppelgangR; Gemma by accession and by
manual curation), and response-signature analyses of these cohorts exist (Gaujoux 2019, Sakaram 2021).

1. **Placebo-anchored interactions per gene and per signature**: for ACT1 (infliximab vs placebo),
   PURSUIT (golimumab vs placebo) and UNIFI (ustekinumab vs placebo), the marker-by-treatment
   interaction with its profile-likelihood interval, beside the within-arm associations.
2. **Adjustment for molecular inflammation**: every within-arm and interaction estimate is shown
   adjusted for the study's inflammation score, with the unadjusted estimate beside it, so a user
   can see how much of a gene's apparent response association is the inflammation axis.
3. **Independence audit shipped as data**: array-level (decompressed CEL content hash),
   profile-level (cross-series expression correlation) and person-level (cross-platform
   person-stable gene panel) flags, with every matched pair. Seven widely reused GEO series hold
   five independent cohorts; the app never pools a cohort with its re-profiled or re-deposited copy.
4. **Label provenance**: each response label carries the GEO characteristics field it was read
   from, and alternative endpoints are kept as separate labels (e.g. the GSE12251 healing label for
   ACT1 patients), never merged.
5. **One estimator, matching a frozen analysis**: the per-cohort Firth logistic models and fixed-
   effect pooling are the study's frozen code (`lib_estimators.R`, tag `freeze-1`), so atlas numbers
   for the study's markers equal the paper's tables.

## What the atlas must not claim

- First IBD transcriptomic database, or first gene lookup across infliximab responder datasets
  (IBDTransDB).
- First detection of duplicate profiles across platforms (doppelgangR), or first report that
  GSE12251 and GSE14580 are subsets of GSE23597 and GSE16879 (Sakaram et al. 2021).
- First anti-TNF treatment atlas (Thomas et al. 2024, single-cell).
- Any predictive claim for a gene: the atlas reports associations with intervals, BH q-values
  over the gene universe, and its own null result for the study's primary marker.

## Residual uncertainty

- Searches cover PubMed and the open web on 6 Dec 2026. A web app without a paper, or a paper
  indexed under other terms, could have been missed.
- Not checked: which datasets IBDTransDB's five infliximab comparisons use (its Supplementary
  Table S2). If they include both members of an overlapping pair, that is a concrete example for
  the resource paper; it needs reading the supplement or the app before it can be stated.
