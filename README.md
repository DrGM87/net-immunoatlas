# NET-ImmunoAtlas

**Integrative surfaceome safety, RIP1-Tag2 cross-species translation and SSTR2 peptide-MHC immunogenicity atlas for neuroendocrine tumours**

Author: **A. Z. Abdelaal, MBBCh, PGD** | github.com/DrGM87

- Live app (GitHub Pages static mirror): https://drgm87.github.io/net-immunoatlas/
- Serverless API + app: the Modal endpoint printed by `modal deploy modal_serve.py` (append `/api/docs` for the OpenAPI console)
- Previews: `web/preview.png`, `preview_intro.png`, `preview_sankey.png`, `preview_safety.png`, `preview_mouse.png`, `preview_vaccine.png`, `preview_scorer.png`, `preview_model.png`, `preview_controls.png`, `preview_methods.png`, `preview_conclusion.png`, `preview_footer.png`

> **Conceptual AI work, not a wet-lab trial.** Every number, ranking and structure in this atlas is a theoretical prediction computed from public data. Nothing has been tested at the bench, and predictions may be wrong. Not medical advice; no patient data were used.

A login-free, zero-database **visual atlas** built on public human and murine neuroendocrine tumour data. It is written for **CAR-NK** and peptide-vaccine research: the 28-gene panel contains 16 CAR targets, 5 NK-cell ligands (MICA, MICB, ULBP1, PVR, NECTIN2), 2 NK checkpoints (HLA-E, CD47), the IL-15 armoring handle and TGFB1, and the T-cell arm is peptide vaccination, not CAR-T. The interface is one linear path of seven numbered chapters. Each chapter is one question, answered by interactive charts, a 3D scene and a one-line verdict:

- **00 Introduction** - why the atlas exists, credited histology figures, and an overview Sankey diagram of the whole study.
- **01 Safety** - which surface antigens open a clean first-in-human window in human GEP-NET subtypes versus GTEx vital organs.
- **02 Mouse** - how RIP1-Tag2 stage expression maps onto human PanNET and which human targets share identical extracellular loops with their mouse orthologs.
- **03 Vaccine** - which NET antigen peptides are predicted to be presented by MHC class I and to look foreign to T-cell receptors (NET-EpiRank).
- **04 Validation** - how the ESM-2 immunogenicity head was trained and tested: ROC, precision-recall, calibration, held-out folds, ablations, bootstrap CI, shuffled-label control, component correlation.
- **05 Methods** - the pipeline at a glance, the IEDB training-set filter Sankey, the Modal compute ledger, weight-sensitivity and leave-one-out charts, and a list of ways the work could be wrong.
- **06 Conclusion** - the three working answers, what would falsify each one, and the status disclaimer.

## Interface: a four-step visual path

- **Path bar**: a sticky step indicator (01 Safety, 02 Mouse, 03 Vaccine, 04 Model) with scroll-spy and a thin scroll-progress line; each chapter ends with a "Next" button and a one-line answer.
- **3D scenes** (three.js r147, classic build):
  - Hero and step 03 show the SSTR2 receptor from AlphaFold DB (`AF-P30874-F1`, 369 C-alpha atoms) as a tube coloured by UniProt topology (blue extracellular loops, grey transmembrane, violet intracellular), with glowing hotspot spheres sized and coloured by NET-EpiRank. A "Mouse match" mode dots every extracellular residue: teal identical in mouse, red different. Hover shows residue values; click opens the residue card.
  - Step 01 has a "3D view" toggle: a 3D bubble chart (vital-organ max x tumour median x percent positive, size = TWS, colour = risk tier) with a translucent "safe window" slab, orbit controls, hover tooltips and click-to-open.
- **Charts** (Plotly 2.35.2, light instrument theme): therapeutic-window bubble scatter with cohort switch, ranked Therapeutic Window Score bars, 28-gene x 20-column tumour / GTEx heatmap, five-stage RIP1-Tag2 trajectories, cross-species quadrant, SSTR2 domain identity bars, 369-residue hotspot track, 16 x 12 peptide-HLA binding heatmap, top-ranked peptide bars, ROC, PR, calibration, fold AUROC, model ablation bars, weight donut, and a live scoring result with a ring gauge, contribution bars and a 12-HLA affinity chart.
- **On-demand explanations**: every chart has a "?" button that opens a short "what it is / how to read it" note with clickable dashed glossary terms; a 39-term glossary drawer sits behind the Glossary button.
- **Evidence drawers**: clicking any gene, bridge point, peptide, bar, heatmap cell or 3D residue opens a side card with an "In plain words" sentence and small bar breakdowns (cohort scores, organ expression, HLA affinities, covering peptides).
- **Design system**: warm paper background with a dot grid, ink type, one signal blue plus semantic teal / amber / red / violet; Space Grotesk, DM Sans and IBM Plex Mono; frosted cards; scroll reveals; reduced-motion support; responsive down to 390 px.
- **Header and footer**: masthead with "Computational immuno-oncology - in silico" caption, an amber "In silico" pill, a 7-step path bar; a colophon footer with data provenance, compute ledger, links, a copyable citation and the conceptual-study disclaimer.
- **Figures with local copies**: three Wikimedia Commons photographs (human pancreatic islet double immunostain, chromogranin A and synaptophysin NET immunostains) are downloaded into `web/img/` with licence and author in `web/data/image_credits.json`. Nothing is hot-linked.
- **Disclaimer placement**: hero flag, a full-width band under the hero, chapter 06 status card, scorer note and footer.

## The three views

### 01 Surfaceome safety and first-in-human window

- **Cohorts**: GSE98894 GEP-NET (n=212: PanNET 113, siNET 81, rNET 18; primary 130, metastasis 82) and GSE118014 PanNET replication (n=33, all tumours), against GTEx v10 median TPM across 68 tissues.
- **Therapeutic Window Score (TWS)** for each of 28 panel genes and each tumour cohort:
  - `RawWindow = median_tumour - 1.25 * max(Tier1 vital organ) - 0.35 * mean(Tier1 vital organ)`
  - `window_norm = clip(RawWindow / 6, 0, 1)`
  - `TWS = 100 * (0.60 * window_norm + 0.30 * pct_positive/100 + 0.10 * has_ectodomain)`
  - Tier-1 vital organs: heart left ventricle, heart atrial appendage, lung, liver, kidney cortex, brain cortex, brain cerebellum, whole blood, aorta. Tier-2 reference: pancreas, terminal ileum, colon, stomach, pituitary, adrenal gland, skin.
  - Risk flag from the highest Tier-1 organ: `> 4.5` log2 TPM+1 = HIGH_OFF_TUMOR_RISK, `> 2.5` = MODERATE_CAUTION, otherwise CLEAN_VITAL_WINDOW.
- **Replication**: Spearman rho across the 28-gene panel between GSE98894 PanNET medians and GSE118014 medians = 0.7275 (p = 1.15e-5, 28 genes).
- **Charts**: therapeutic-window bubble scatter and a 3D variant (click a gene for its evidence card), 14-bar Therapeutic Window Score ranking, 28 x 20 tumour/tissue heatmap.

### 02 RIP1-Tag2 to human PanNET bridge

- **Murine cohort**: GSE73514, Affymetrix MoGene 1.0 ST (GPL6246), 22 samples across five stages: Normal Islet (3), Hyperplastic Islet (3), Angiogenic Islet (3), Insulinoma Tumor (5), Met-Like Primary / Liver Metastasis (8).
- **Human progression reference**: GSE73339 (29 human PanNET: 20 primary, 9 metastasis). GEO annotates this series as *Homo sapiens* on GPL6244 (human Gene 1.0 ST), so it is used as a human primary-to-metastasis reference and not as murine data. The original blueprint mislabelled it as mouse.
- **Ectodomain identity**: UniProtKB `Topological domain` segments described as Extracellular are concatenated per protein (mature-chain fallback only where no topological domain annotation exists and a membrane/secreted keyword or transmembrane feature is present); human and mouse ectodomains are aligned globally (BLOSUM62, gap open -10, extend -0.5) and identity is exact matches over alignment columns.
- **SSTR2 domain discovery (human P30874 vs mouse P30875, positional identity)**:
  - ECD1 (aa 1-43): 67.4%
  - ECL1 (aa 104-118): **100.0%** (`ALVHWPFGKAICRVV`)
  - ECL2 (aa 182-207): **100.0%** (`GLRSNQWGRSSCTINWPGESGAWYTG`)
  - ECL3 (aa 279-288): 90.0%
  - Whole ectodomain: 84.0%, just under the 85% rule, so the full ectodomain is flagged "Requires Murine Surrogate scFv" while the 100% ECL1/ECL2 loops identify the loop-directed cross-reactive scFv route.
- **Verdict rules**: Cross-Reactive scFv Candidate (ectodomain identity >= 85% and RIP1-Tag2 insulinoma median > 5.0 log2), Requires Murine Surrogate scFv (expressed in both species, identity < 85% or not computable), NSG Human Xenograft Only (low or absent RIP1-Tag2 expression or no direct ortholog).
- **Charts**: five-stage median trajectories (toggleable gene chips), cross-species identity vs expression quadrant with the 85% / 5.0 rules drawn, SSTR2 domain identity bars with the ECL1/ECL2 call-out.
- **Array honesty**: mouse NKG2D ligands (Raet1e, H60a, Ulbp1) and H2-T23 are not on GPL6246; those rows are left blank rather than imputed.

### 03 NET-EpiRank peptide ranker

- **Candidate library**: 16,134 peptides (8, 9, 10 and 11-mers) from SSTR2 (P30874, all 1,442 windows) plus DLL3, CDH17, SEZ6, INSM1, SYP and CHGA. Each window is tagged from UniProt topology as `Strict_Extracellular`, `Juxtamembrane_Extended_ECD` (+/-5 aa into the membrane) or `Transmembrane_Intracellular`.
- **MHCflurry 2.1.2** presentation prediction for every peptide against 12 HLA class-I supertypes (A*01:01, A*02:01, A*03:01, A*11:01, A*24:02, B*07:02, B*08:01, B*15:01, B*27:05, B*35:01, B*40:01, C*07:02): affinity (nM), processing score and presentation percentile. Empty flanks (synthetic windows).
- **ESM-2 (650M) TCR-immunogenicity head** trained from scratch on NIH IEDB human MHC class-I T-cell assays:
  - 126,289 human class-I assays fetched, 74,323 clean 8-11mers (standard 20 AA), 51,770 sequence-allele pairs after majority vote, 30,934 unique peptides (38.4% positive) after sequence-level majority vote and dropping ambiguous ties.
  - Features: ESM-2 mean-pooled full-peptide embedding (1280), central TCR-bulge P4..P(L-1) mean embedding (1280), max-pooled embedding (1280), 8 physicochemical features, 646 sequence descriptors (positional one-hot, length, composition, dipeptides).
  - Head A: StandardScaler -> PCA(256) -> LightGBM on PCA + descriptors. Head B: StandardScaler -> MLP 768-192 (BatchNorm, GELU, dropout) on GPU. Equal-weight blend.
  - Validation: 5-fold GroupKFold grouped by the central 5-mer `seq[2:7]` (near-identical peptides never cross folds). Out-of-fold AUROC and AUPRC are reported below.
- **NET-EpiRank score (0-100)**: `100 * (0.45 * presentation_term + 0.35 * p_tcr_ESM2 + 0.20 * HLA_promiscuity_fraction)`, where `presentation_term = 1 - clip(best_presentation_percentile / 2.0, 0, 1)` and promiscuity is the fraction of the 12 HLA supertypes with affinity < 500 nM.
- **Top findings**: best SSTR2 peptide GRSSCTINW (ECL2, residues 189-197, EpiRank 73.13, best HLA-B*27:05 IC50 116.9 nM, 100% mouse-identical); best peptide across all antigens KANPPAVTF (CDH17, EpiRank 82.29, HLA-C*07:02 IC50 36.4 nM). 10,408 of 16,134 windows are Strict_Extracellular.
- **Live scorer**: `POST /api/score-peptide` returns exact precomputed MHCflurry + ESM-2 values for library peptides, otherwise the learned allele anchor-frequency model and TCR-contact biophysics; the same fallback runs client-side if the API is unreachable (for example on the static mirror).

## Validation (out-of-fold, leak-free GroupKFold)

| Metric | Value |
| :--- | :--- |
| Blend OOF ROC-AUC | **0.7035** |
| Blend OOF PR-AUC | **0.6124** |
| Fold AUROC range | 0.6788 to 0.7174 (5 folds) |
| LightGBM head OOF AUROC | 0.6920 |
| MLP head OOF AUROC | 0.6855 |
| Biophysical-only baseline AUROC | 0.5876 |
| Training peptides (IEDB) | 30,934 (11,883 positive, 38.4%) |
| Bootstrap 95% CI on blend AUROC (2,000 resamples) | **0.6976 to 0.7091** |
| Shuffled-label control, same LightGBM head | **0.5068** (chance) |
| Expected calibration error (10 bins) | 0.0744 |

## Proof-of-concept compute (Modal)

Three real compute runs back the page. None of them is a biological experiment; all are reproducible with one command.

1. **`modal_pipeline.py --steps B,C`** (L4 GPU + CPU): trained the ESM-2 head on 30,934 IEDB peptides (out-of-fold AUROC 0.7035), saved the out-of-fold predictions (`epirank_oof.parquet`), bootstrapped the AUROC (2,000 resamples, 95% CI 0.6976 to 0.7091), retrained the identical LightGBM head on shuffled labels (control AUROC 0.5068) and rescored 16,134 candidate peptides with MHCflurry 2.1.2.
2. **`modal_analysis.py`** (CPU, 1.1 s): 20,000 Dirichlet weight draws around 45 / 35 / 20 recompute NET-EpiRank for all 420 payload peptides; reports top-20 membership frequency, rank intervals, leave-one-component-out correlations, expected calibration error and the component correlation matrix. Artifact: `analysis_robustness.json`.
3. **`modal_serve.py`**: FastAPI app serving the static site plus `POST /api/score-peptide` (exact lookup for library peptides, anchor + chemistry fallback otherwise), 60 s scale-down.

Google Colab is not needed: the GPU training fits a Modal L4 job and the analysis is a 1-second CPU job, both already wired.

## Repository layout

```text
net-immunoatlas/
├── modal_pipeline.py        # Function A (CPU expression + bridge), B (L4 ESM-2 head + CI + control), C (MHCflurry)
├── modal_analysis.py        # robustness job: weight Monte-Carlo, leave-one-out, ECE, component correlation
├── modal_serve.py           # FastAPI static app + POST /api/score-peptide on modal.run
├── build_local_fallback.py  # writes web/data/bundle.js for offline / GitHub Pages use
├── verify_build.py          # automated QA gate (JSON schema, blind-CV grep, JS syntax, optional live URL)
├── README.md
└── web/
    ├── index.html           # seven-step path: hero, 00 intro, 01 safety, 02 mouse, 03 vaccine, 04 validation, 05 methods, 06 conclusion
    ├── styles.css           # design system v3 (paper, ink, signal blue; Space Grotesk / DM Sans / IBM Plex Mono)
    ├── app.js               # Plotly charts (incl. two Sankeys), drawers, glossary, live scorer, scroll-spy
    ├── scenes3d.js          # three.js scenes: SSTR2 fold viewer + 3D gene window
    ├── img/                 # downloaded, credited photographs (no hot-linking)
    ├── vendor/
    │   ├── plotly-2.35.2.min.js
    │   ├── three.min.js     # three.js r147 (classic build)
    │   └── OrbitControls.js # examples/js orbit controls for r147
    └── data/
        ├── surfaceome_safety.json
        ├── riptag2_bridge.json
        ├── sstr2_epirank.json
        ├── analysis_robustness.json  # from modal_analysis.py
        ├── image_credits.json        # author, licence and source per photograph
        ├── bundle.js        # offline bundle of the JSON files
        ├── sstr2_af.pdb     # AlphaFold DB AF-P30874-F1 model v6 (source of the C-alpha coordinates)
        └── sstr2_fold.js    # 369 C-alpha positions + pLDDT for the 3D viewer
```

### Figure credits

- `web/img/islet_immunostaining.jpg` - "Human pancreatic islet", Afferent, Wikimedia Commons, CC BY-SA 3.0.
- `web/img/net_chromogranin.jpg` - "Gastric neuroendocrine tumor (chromogranin), intermed. mag", CoRus13, Wikimedia Commons, CC BY-SA 4.0.
- `web/img/net_synaptophysin.jpg` - "Gastric neuroendocrine tumor - synaptophysin, intermed. mag", CoRus13, Wikimedia Commons, CC BY-SA 4.0.

## Reproduce

```bash
# 1. Pipeline (A ~35 s, B ~12 min on L4, C ~5 min CPU): writes artifacts to the Modal volume
modal volume create net-immunoatlas-vol
modal run modal_pipeline.py

# 2. Pull artifacts locally
modal volume get net-immunoatlas-vol surfaceome_safety.json web/data/surfaceome_safety.json --force
modal volume get net-immunoatlas-vol riptag2_bridge.json web/data/riptag2_bridge.json --force
modal volume get net-immunoatlas-vol sstr2_epirank.json web/data/sstr2_epirank.json --force

# 2b. Robustness job (reads the volume, writes analysis_robustness.json)
modal run modal_analysis.py
modal volume get net-immunoatlas-vol analysis_robustness.json web/data/analysis_robustness.json --force

python build_local_fallback.py

# 3. QA gate
python verify_build.py

# 4. Deploy the serverless app
modal deploy modal_serve.py
python verify_build.py --url https://<workspace>--net-immunoatlas-web.modal.run
```

Local preview without a server: open `web/index.html` (uses `data/bundle.js`). Local preview with the API: serve `web/` with any static server; the scorer falls back client-side when `/api/score-peptide` is absent.

## Verification gate

`verify_build.py` asserts:

1. `surfaceome_safety.json`: 28 genes, PanNET n >= 110, siNET n >= 70, GSE118014 n == 33, >= 15 GTEx tissues, zero NaN/Infinity.
2. `riptag2_bridge.json`: 28 human-mouse pairs, all 5 stages per gene, SSTR2 ECL1 and ECL2 identity == 100.0%, zero NaN/Infinity.
3. `sstr2_epirank.json`: >= 100 scored SSTR2 peptides, 12 HLA supertypes, 369-residue topology map, 12-allele affinities on every SSTR2 peptide, out-of-fold ROC-AUC >= 0.68, bootstrap CI brackets the AUROC, shuffled-label control within 0.45 to 0.55, zero NaN/Infinity.
3b. `analysis_robustness.json`: 20,000 weight draws, 20-peptide stability list, leave-one-out for 3 ingredients, ECE in range, 4x4 component correlation, zero NaN/Infinity.
3c. figures: three locally stored JPEGs (> 50 KB each) referenced by the HTML, no hot-linked Wikimedia URLs, three credits with licence and source, and the conceptual-study disclaimer present in the HTML.
4. Blind screening: zero case-insensitive matches for the first name or the personal domain in any project text file; zero em or en dashes in prose and code; the author line present.
5. `node --check web/app.js` and `web/scenes3d.js`, fold bundle sanity (369 C-alpha positions + pLDDT), Python compile of both Modal modules.
6. HTML references and asset presence (Plotly, three.js, OrbitControls, scenes3d.js, sstr2_fold.js, bundle.js).
7. With `--url`: live page 200, `/api/health`, `POST /api/score-peptide` for `ALVHWPFGK`, and `/data/sstr2_epirank.json`.

A browser pass additionally verifies the rendered DOM (15 Plotly charts, both WebGL scenes, glossary, drawers, cohort switch, 3D toggle, live scorer preset and fallback path, 390 px layout with zero horizontal overflow).

## Data provenance and corrections

- **GSE98894** (Alvarez and Califano, Nat Genet 2018): 212 GEP-NET tumours. Observed subtype counts are PanNET 113, siNET 81, rNET 18 (a commonly quoted 116/81/48 breakdown does not match the series matrix). Counts are raw counts per sample; converted to log2(CPM+1) with library size = total sample counts.
- **GSE118014**: 33 PanNET log2 TPM samples (MEN1/DAXX/ATRX annotated, all tumours). NECTIN2 is stored under the legacy symbol PVRL2 and is mapped.
- **GTEx v10** median TPM file: 68 tissue columns in the file (not 54), including cultured cells and sub-tissue dissections; all are carried in the payload, 16 curated tissues are shown in the heatmap.
- **GSE73514**: 22 staged RIP1-Tag2 mouse samples on GPL6246. Probe to gene mapping picks the highest-mean probe per gene.
- **GSE73339**: 29 human PanNET samples on GPL6244 (GEO organism Homo sapiens). Used for the human primary versus metastasis chart, not as mouse data.
- **UniProtKB REST**: 56 records (28 human + 28 mouse). SSTR2 extracellular segments match UniProt topology exactly: 1-43, 104-118, 182-207, 279-288.
- **NIH IEDB** (`tcell_search`): human, MHC class I, ordered by `linear_sequence.asc` with `Prefer: count=exact` paging at 10,000 rows per request.

## Attribution and licence

Code and generated artifacts: A. Z. Abdelaal, MBBCh, PGD (github.com/DrGM87). Public data remain subject to the source terms of NCBI GEO, GTEx, UniProtKB and NIH IEDB. Research prototype only; not for clinical use.
