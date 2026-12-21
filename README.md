# NET-ImmunoAtlas

**Integrative surfaceome safety, RIP1-Tag2 cross-species translation and SSTR2 peptide-MHC immunogenicity atlas for neuroendocrine tumours**

Author: **A. Z. Abdelaal, MBBCh, PGD** | github.com/DrGM87

- Live app (GitHub Pages static mirror): https://drgm87.github.io/net-immunoatlas/
- Serverless API + app: the Modal endpoint printed by `modal deploy modal_serve.py` (append `/api/docs` for the OpenAPI console)
- Previews: `web/preview.png` (hero and tour entry points), `web/preview_tour.png` (guided tour running), `web/preview_bridge.png`, `web/preview_epirank.png` (learning goals and validation tiles)

A login-free, zero-database **teaching and research atlas** built on public human and murine neuroendocrine tumour data. It is written so a medical student can follow it without prior immunology or bioinformatics: a plain-language primer, learning goals for every view, an explanation for every chart and table, a 40-term glossary and a guided tour. Three linked views answer three questions a CAR-NK or vaccine programme has to settle before the bench:

1. **Surfaceome safety** - which surface antigens and NK checkpoint ligands open a clean first-in-human window in human GEP-NET subtypes versus GTEx vital organs.
2. **RIP1-Tag2 bridge** - how murine RIP1-Tag2 stage expression maps onto human PanNET and which human targets share identical extracellular loops with their mouse orthologs.
3. **NET-EpiRank** - which SSTR2 and NET antigen peptides are predicted to be presented by MHC class I and to carry TCR-facing immunogenicity, from a model validated on real human IEDB T-cell assays.

## Teaching layer (medical students)

Every element is explained in place, so the atlas doubles as a tutorial:

- **Start here primer** (`#primer`): four short concepts (the disease, the safety problem, the mouse test, how T cells see a peptide) and three question cards that open the three views.
- **Learning goals** at the top of each view: the question, four learning objectives and clickable key terms.
- **What it is / How to read it / What it means** strips on every main chart, plus compact "how to read" notes on every table and side card.
- **Glossary**: 40 plain-language definitions (SSTR2, CAR-NK, scFv, ectodomain, ECL, IC50, HLA, ESM-2, AUROC, NET-EpiRank and more). Any dotted-underlined term opens its entry; the Glossary button lists all of them.
- **Plain-word summaries** inside every evidence card: gene card, bridge card, peptide card, residue card and the live scorer result each open with an "In plain words" sentence.
- **Guided tour**: nine steps that switch views, scroll to each chart, highlight the card being discussed and explain what to look for.
- **Model walkthrough**: a collapsible step-by-step description of how the ESM-2 immunogenicity model was trained and tested.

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
- **Charts**: interactive therapeutic-window scatter (click a gene for its evidence card), 28 x 20 tumour/tissue heatmap, sortable scorecard with CSV export.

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

## Repository layout

```text
net-immunoatlas/
├── modal_pipeline.py        # Function A (CPU expression + bridge), B (L4 ESM-2 head), C (MHCflurry)
├── modal_serve.py           # FastAPI static app + POST /api/score-peptide on modal.run
├── build_local_fallback.py  # writes web/data/bundle.js for offline / GitHub Pages use
├── verify_build.py          # automated QA gate (JSON schema, blind-CV grep, JS syntax, optional live URL)
├── README.md
└── web/
    ├── index.html
    ├── styles.css
    ├── app.js
    ├── vendor/plotly-2.35.2.min.js
    └── data/
        ├── surfaceome_safety.json
        ├── riptag2_bridge.json
        ├── sstr2_epirank.json
        └── bundle.js
```

## Reproduce

```bash
# 1. Pipeline (A ~35 s, B ~12 min on L4, C ~5 min CPU): writes artifacts to the Modal volume
modal volume create net-immunoatlas-vol
modal run modal_pipeline.py

# 2. Pull artifacts locally
modal volume get net-immunoatlas-vol surfaceome_safety.json web/data/surfaceome_safety.json --force
modal volume get net-immunoatlas-vol riptag2_bridge.json web/data/riptag2_bridge.json --force
modal volume get net-immunoatlas-vol sstr2_epirank.json web/data/sstr2_epirank.json --force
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
3. `sstr2_epirank.json`: >= 100 scored SSTR2 peptides, 12 HLA supertypes, 369-residue topology map, 12-allele affinities on every SSTR2 peptide, out-of-fold ROC-AUC >= 0.68, zero NaN/Infinity.
4. Blind screening: zero case-insensitive matches for the first name or the personal domain in any project text file; zero em or en dashes in prose and code; the author line present.
5. `node --check web/app.js` and Python compile of both Modal modules.
6. HTML references and asset presence.
7. With `--url`: live page 200, `/api/health`, `POST /api/score-peptide` for `ALVHWPFGK`, and `/data/sstr2_epirank.json`.

A browser pass additionally verifies the rendered DOM (Plotly SVGs in each view, lens presets, live scorer) and saves `web/preview.png`.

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
