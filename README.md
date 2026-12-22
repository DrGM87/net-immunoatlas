# NET-ImmunoAtlas

**Integrative surfaceome safety, RIP1-Tag2 cross-species translation and SSTR2 peptide-MHC immunogenicity atlas for neuroendocrine tumours**

Author: **A. Z. Abdelaal, MBBCh, PGD** | github.com/DrGM87

[![Live static mirror](https://img.shields.io/badge/live-github%20pages-0F9D8C?style=flat-square)](https://drgm87.github.io/net-immunoatlas/)
[![Gates](https://img.shields.io/badge/gates-133%20static%20%2F%20137%20live-2E5BFF?style=flat-square)](#verification-gate)
[![Out-of-fold AUROC](https://img.shields.io/badge/out--of--fold%20AUROC-0.7035-6D4AFF?style=flat-square)](#validation)
[![Scope](https://img.shields.io/badge/scope-CAR--NK%20%2B%20peptide%20vaccine-14161A?style=flat-square)](#what-the-atlas-answers)
[![Status](https://img.shields.io/badge/status-conceptual%20in--silico%20study-E19000?style=flat-square)](#limitations)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%20Modal-3B4150?style=flat-square)](#reproduce)

> **Conceptual AI work, not a wet-lab trial.** Every number, ranking and structure in this atlas is a theoretical prediction computed from public data. Nothing has been tested at the bench, and predictions may be wrong. Not medical advice; no patient data were used.

![NET-ImmunoAtlas hero: "Can we target a NET safely?" with a rotating 3D SSTR2 model, in-silico disclaimer pill and four headline statistics](web/preview.png)

A login-free, zero-database **visual atlas** built on public human and murine neuroendocrine tumour data. It is written for **CAR-NK** and peptide-vaccine research: the 28-gene panel contains 16 CAR targets, 5 NK-cell ligands (MICA, MICB, ULBP1, PVR, NECTIN2), 2 NK checkpoints (HLA-E, CD47), the IL-15 armoring handle and TGFB1, and the T-cell arm is peptide vaccination, not CAR-T. The interface is one linear path of eight numbered chapters. Each chapter is one question, answered by interactive charts, a 3D scene, tables and a one-line verdict.

- Live app (GitHub Pages static mirror): https://drgm87.github.io/net-immunoatlas/
- Serverless API + app: the Modal endpoint printed by `modal deploy modal_serve.py` (append `/api/docs` for the OpenAPI console)
- Screenshots: 17 captures in `web/preview*.png`, embedded below

## Contents

- [At a glance](#at-a-glance)
- [Preview](#preview)
- [What the atlas answers](#what-the-atlas-answers)
- [How it works](#how-it-works)
- [Data and cohorts](#data-and-cohorts)
- [Methods in detail](#methods-in-detail)
- [Results at a glance](#results-at-a-glance)
- [Validation](#validation)
- [Compute ledger](#compute-ledger)
- [Reproduce](#reproduce)
- [Verification gate](#verification-gate)
- [Repository layout](#repository-layout)
- [Data provenance and corrections](#data-provenance-and-corrections)
- [Limitations](#limitations)
- [Citation](#citation)
- [Attribution, licence and figure credits](#attribution-licence-and-figure-credits)

## At a glance

| Item | Value |
| :--- | :--- |
| Candidate genes | 28: 16 CAR-NK targets, 5 NK-cell ligands, 2 NK checkpoints, IL-15 armoring, TGFB1, 3 NET markers |
| Human GEP-NET discovery cohort | GSE98894: 212 tumours (PanNET 113, siNET 81, rNET 18; 130 primary, 82 metastasis) |
| Replication cohort | GSE118014: 33 PanNET (28-gene ranking Spearman rho 0.7275, p = 1.15e-5) |
| Normal tissue baseline | GTEx v10: 68 tissue columns, 9 tier-1 vital organs scored |
| Mouse translatability | GSE73514: 22 RIP1-Tag2 samples across 5 stages (3 / 3 / 3 / 5 / 8) |
| Human progression reference | GSE73339: 29 human PanNET (20 primary, 9 metastasis) |
| Peptides scored | 16,134 windows (1,802 unique sequences) from 7 antigens, lengths 8 to 11, 12 HLA class-I alleles |
| T-cell model training set | 30,934 unique peptides from 74,323 NIH IEDB assays (11,883 positive), GroupKFold by central 5-mer |
| Out-of-fold AUROC / PR-AUC | **0.7035 / 0.6124** (bootstrap 95% CI 0.6976 to 0.7091; shuffled-label control 0.5068) |
| Fold-grouping sensitivity | 7-mer group key gives out-of-fold AUROC **0.7093** vs 0.7035 for the shipped central 5-mer (delta +0.0058) |
| SSTR2 cross-species | whole ectodomain 84.0% identical human vs mouse; ECL1 and ECL2 100.0% |
| Structure | AlphaFold AF-P30874-F1 (369 C-alpha atoms) + 7XNA superposition (293 residues, C-alpha RMSD 3.42 A) |
| The page | 8 chapters, 34 Plotly charts, 2 three.js scenes, 5 Sankeys, 2 sortable or filterable tables, 50-term glossary, live scorer |

## Preview

All screenshots were captured at 1280 x 860 from the running site and stored in `web/` (no hot-linking).

<table>
<tr>
<td width="50%" align="center"><img src="web/preview_safety.png" width="430" alt="Safety chapter: therapeutic window scatter and ranked Therapeutic Window Score bars"><br><sub><b>01 Safety.</b> Therapeutic window scatter (vital-organ max vs tumour median, bubble = percent positive) beside the ranked TWS bars for the chosen cohort.</sub></td>
<td width="50%" align="center"><img src="web/preview_scorecard.png" width="430" alt="Sortable 28-gene scorecard table"><br><sub><b>The scorecard.</b> All 28 genes sortable by TWS, risk flag, vital max and organ, tumour median, percent positive, ectodomain, bridge verdict and metastasis delta.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_playground.png" width="430" alt="Weight playground with three sliders re-ranking the Therapeutic Window Score"><br><sub><b>Weight playground.</b> Three sliders re-rank the TWS live and report the rank correlation with the shipped 60 / 30 / 10 order.</sub></td>
<td align="center"><img src="web/preview_nk.png" width="430" alt="NK synapse chapter: NK ligand panel by subtype and per-tumour NK balance scatter"><br><sub><b>02 NK synapse.</b> NK-side genes by subtype and the per-tumour balance of activating ligands against brakes (212 tumours).</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_nk_matrix.png" width="430" alt="16 x 16 CAR-target co-expression heatmap and correlation with the NK balance"><br><sub><b>Co-expression.</b> 16 x 16 CAR-target matrix with a Spearman rho / co-positive % toggle, beside the CAR targets that track the NK balance.</sub></td>
<td align="center"><img src="web/preview_mouse.png" width="430" alt="Mouse chapter: five-stage RIP1-Tag2 trajectory plot"><br><sub><b>03 Mouse.</b> Five-stage RIP1-Tag2 trajectories with 12 toggleable gene chips (SSTR2, TGFB1 and PVR always included).</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_verdict.png" width="430" alt="Verdict-rule Sankey diagram from 28 genes to cross-reactive, surrogate, xenograft-only and reference"><br><sub><b>The verdict as a flow.</b> 28 genes to 16 CAR-NK targets and 12 reference genes, then to 7 cross-reactive, 4 mouse surrogate, 5 xenograft only.</sub></td>
<td align="center"><img src="web/preview_vaccine.png" width="430" alt="SSTR2 3D card with Hotspots, Mouse match, Accessibility and 7XNA fit modes beside the 369-residue hotspot track"><br><sub><b>04 Vaccine, part 1.</b> SSTR2 in 3D (topology, hotspots, mouse match, solvent accessibility, 7XNA overlay) beside the 369-residue EpiRank track.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_peptide.png" width="430" alt="Filterable peptide table with domain, length and HLA allele filters"><br><sub><b>Peptide table.</b> 1,862 scored records filterable by domain, length and HLA allele under 500 nM; top 60 by EpiRank, row click opens the peptide card.</sub></td>
<td align="center"><img src="web/preview_scorer.png" width="430" alt="Live peptide scorer with input sequence, HLA allele selector and result gauge"><br><sub><b>Live scorer.</b> Any 8 to 14-mer against any of 12 HLA alleles, exact for library peptides, learned fallback otherwise, client-side fallback offline.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_model.png" width="430" alt="Validation chapter: out-of-fold ROC and precision-recall curves"><br><sub><b>05 Validation.</b> ROC, precision-recall, calibration, fold AUROC, ablations, bootstrap CI, shuffled-label control and robustness charts.</sub></td>
<td align="center"><img src="web/preview_methods.png" width="430" alt="Methods chapter: safety tier Sankey, library Sankey, compute ledger and robustness charts"><br><sub><b>06 Methods.</b> Compute ledger, IEDB filter Sankey, safety-tier and peptide-library Sankeys, weight sensitivity and leave-one-out.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_sankey.png" width="430" alt="Overview Sankey of the whole study: sources, modules, evidence"><br><sub><b>00 Introduction.</b> Overview Sankey from public sources through the three analysis modules to the evidence each produces.</sub></td>
<td align="center"><img src="web/preview_conclusion.png" width="430" alt="Conclusion chapter: three working answers, falsification tests, status card"><br><sub><b>07 Conclusion.</b> Three working answers, what would falsify each, the status card, a five-question self-check and CSV exports.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_sensitivity.png" width="430" alt="Fold-grouping sensitivity chart: LightGBM, MLP and blend AUROC under central 5-mer and 7-mer grouping keys"><br><sub><b>Fold-grouping sensitivity.</b> Same head, same data, only the GroupKFold key changed from the central 5-mer to a 7-mer: blend AUROC 0.7035 vs 0.7093.</sub></td>
<td valign="top"><b>Audit-response additions</b><br><br>- Gut caveat in the insight cards, scorecard (Gut max column, GI risk badge) and conclusion<br>- Replication nuance: CHGA first and CDH17 8th in GSE118014<br>- Vaccine lede explains why SSTR2 stays a vaccine candidate despite the high-risk CAR flag<br>- Scorer plain text names the best allele when it differs from the selected one<br>- Species alert callout, social share card, mobile overflow fix, MIT LICENSE<br><br><sub>Details in Methods, Validation and Limitations.</sub></td>
</tr>
<tr>
<td align="center"><img src="web/preview_intro.png" width="430" alt="Introduction chapter: plain-language framing, three research lens links and credited islet immunostaining"><br><sub><b>Introduction.</b> Plain-language framing, three research-lens entry links and credited local histology images.</sub></td>
<td valign="top"><b>What to look for</b><br><br>- One linear path: 00 Intro, 01 Safety, 02 NK synapse, 03 Mouse, 04 Vaccine, 05 Validation, 06 Methods, 07 Conclusion<br>- 34 Plotly charts including 5 Sankey diagrams<br>- 2 three.js scenes: SSTR2 fold viewer with 4 colour modes, and a 3D gene window<br>- Every chart has a "?" note; every gene, peptide and residue opens an evidence drawer<br>- Sortable 28-gene scorecard and filterable peptide table<br>- Five-question self-check, CSV exports and print<br><br><sub>Captured at 1280 x 860; responsive down to 390 px.</sub></td>
</tr>
</table>

## What the atlas answers

| Chapter | Question | What you get |
| :--- | :--- | :--- |
| **00 Introduction** | Why does this atlas exist? | Plain-language framing, three research-lens entry links (L1 CAR-NK target and RIP1-Tag2 bridge, L2 SSTR2 dendritic-cell epitope discovery, L3 multi-antigen TIL and TIME resistance), credited histology figures, whole-study Sankey |
| **01 Safety** | Which surface protein leaves healthy organs alone? | Therapeutic window scatter (plus 3D variant), ranked TWS bars, 28 x 20 tumour-organ heatmap, sortable 28-gene scorecard, weight playground, primary to metastasis dumbbell, HPA protein table, gene drawer with vital-organ radar |
| **02 NK synapse** | Would a CAR-NK cell arrive switched on? | NK-synapse panel by subtype, per-tumour NK balance (activation vs brake), 16 x 16 CAR-target co-expression matrix with rho / co-positive toggle, CAR targets tracking the balance |
| **03 Mouse** | Will one binder work in human and mouse? | Five-stage RIP1-Tag2 trajectories, cross-species identity vs expression quadrant, SSTR2 domain identity bars, verdict-rule Sankey, NK-ligand species alert, tumour vs normal islet log2 fold change |
| **04 Vaccine** | Which peptide should a vaccine show? | SSTR2 3D with four colour modes, 369-residue hotspot track, 16 x 12 peptide-HLA heatmap, top peptide bars, filterable peptide table, population coverage, proteome uniqueness, live scorer |
| **05 Validation** | How good is the model, honestly? | ROC, PR, calibration, fold AUROC, ablations, weight donut, bootstrap CI, shuffled-label control, component correlation, fold-grouping sensitivity (5-mer vs 7-mer keys), weight-sensitivity and leave-one-out charts |
| **06 Methods** | What did we do, and how could it fail? | Pipeline at a glance, compute ledger, IEDB filter Sankey, safety-tier and peptide-library Sankeys, robustness charts, list of ways the work could be wrong |
| **07 Conclusion** | What do the data support? | Three working answers, falsification tests, status card, five-question self-check, CSV and print exports |

Interface notes:

- **Path bar**: a sticky step indicator (00 Intro to 07 Conclusion) with scroll-spy and a thin scroll-progress line; each chapter ends with a "Next" button and a one-line answer.
- **3D scenes** (three.js r147, classic build): the hero and step 04 show the SSTR2 receptor from AlphaFold as a tube coloured by UniProt topology, with glowing EpiRank hotspot spheres. Modes: Hotspots, Mouse match (teal identical in mouse, red different), Accessibility (relative solvent accessibility gradient), 7XNA fit (experimental C-alpha overlay). Step 01 has a "3D view" toggle: a 3D bubble chart of vital-organ max x tumour median x percent positive, size = TWS, colour = risk tier, with a translucent safe-window slab.
- **On-demand explanations**: every chart has a "?" button that opens a short "what it is / how to read it" note with clickable dashed glossary terms; a 50-term glossary drawer sits behind the Glossary button.
- **Tables**: a sortable 28-gene scorecard and a filterable peptide table (domain, length, HLA allele under 500 nM; top 60 matches by EpiRank with match counts). Both open the full card on row click.
- **Evidence drawers**: clicking any gene, bridge point, peptide, bar, heatmap cell or 3D residue opens a side card with an "In plain words" sentence, small bar breakdowns, a nine-axis vital-organ radar and the HPA protein row for genes, proteome-uniqueness and IEDB-overlap badges for peptides, relative solvent accessibility for residues.
- **Quiz and exports**: a five-question self-check with explanations at the end, plus CSV downloads for the gene table, top peptides and Sankey tables, and a print / PDF button.
- **Design system**: warm paper background with a dot grid, ink type, one signal blue plus semantic teal / amber / red / violet; Space Grotesk, DM Sans and IBM Plex Mono; frosted cards; scroll reveals; reduced-motion support; responsive down to 390 px.
- **Header and footer**: masthead with "Computational immuno-oncology - in silico" caption, an amber "In silico" pill, an 8-step path bar; a colophon footer with data provenance, compute ledger, links, a copyable citation and the conceptual-study disclaimer.
- **Figures with local copies**: three Wikimedia Commons photographs (human pancreatic islet double immunostain, chromogranin A and synaptophysin NET immunostains) are downloaded into `web/img/` with licence and author in `web/data/image_credits.json`. Nothing is hot-linked.
- **Disclaimer placement**: hero flag, a full-width band under the hero, chapter 07 status card, scorer note and footer.

## How it works

![NET-ImmunoAtlas data flow: public data -> Modal jobs -> static JSON artifacts -> one linear page](docs/architecture.svg)

Four Modal jobs and one local script turn public data into small static JSON files, which the page loads once without any login, database or cookie.

| Artifact (`web/data/`) | Size | Produced by | What it carries |
| :--- | ---: | :--- | :--- |
| `surfaceome_safety.json` | 70.9 KB | `modal_pipeline.py` A | 28 genes x 4 tumour cohorts, GTEx tier-1 / tier-2 medians, TWS components, risk flags, primary and metastasis medians |
| `riptag2_bridge.json` | 40.8 KB | `modal_pipeline.py` A | 28 human-mouse pairs, 5-stage medians, ectodomain identity, SSTR2 domain identity, verdicts, tumour vs normal islet log2 fold change |
| `sstr2_epirank.json` | 1,028 KB | `modal_pipeline.py` B, C | 1,862 peptide records (420 payload + 1,442 SSTR2), 12-allele affinities, ESM-2 pTCR, EpiRank, 369-residue topology track, validation curves, anchor tables |
| `analysis_robustness.json` | 3.2 KB | `modal_analysis.py` | 20,000 weight draws, top-20 stability, leave-one-out, expected calibration error, component correlation |
| `nk_synapse.json` | 18.7 KB | `modal_enrich.py` | 212 sample scores (activation, brake, balance), 16 x 16 co-expression and co-positivity matrices, per-cohort NK panel, rank correlation with the balance |
| `enrich_tables.json` | 2.6 KB | `modal_enrich.py` | Windows by gene and length, per-allele binder counts, IEDB overlap flags |
| `structure_extra.json` | 9.0 KB | `modal_enrich.py` | 369 relative solvent accessibility values, 7XNA Kabsch overlay coordinates |
| `hpa_protein.json` | 16.7 KB | local fetch | Human Protein Atlas protein tissue specificity, distribution and expression cluster for 28 genes |
| `population_coverage.json` | 6.5 KB | `compute_local_enrich.py` | IEDB Population Coverage algorithm on AFND genotype frequencies, 5 populations, top 20 peptides and two sets |
| `proteome_uniqueness.json` | 36.2 KB | `compute_local_enrich.py` | Central-core scan of 1,802 peptides against 20,429 reviewed human proteins |
| `sstr2_fold.js` | 7.5 KB | AlphaFold DB | 369 C-alpha positions and pLDDT for the 3D viewer (source: `sstr2_af.pdb`, 235.9 KB) |
| `bundle.js` | 1,233 KB | `build_local_fallback.py` | Offline bundle of the ten JSON artifacts for file:// and GitHub Pages |

## Data and cohorts

| Dataset | Role | n | Source | Notes |
| :--- | :--- | ---: | :--- | :--- |
| **GSE98894** | Human GEP-NET discovery | 212 | GEO (Alvarez and Califano, Nat Genet 2018) | Observed subtype counts are PanNET 113, siNET 81, rNET 18; primary 130, metastasis 82. Raw counts converted to log2(CPM+1) with library size = total sample counts |
| **GSE118014** | PanNET replication | 33 | GEO | Ready log2 TPM matrix (MEN1 / DAXX / ATRX annotated). 28-gene ranking correlation with GSE98894 PanNET: Spearman rho 0.7275 |
| **GTEx v10** | Normal tissue baseline | 68 tissue columns | GTEx (bulk RNA-seq gene median TPM) | 9 tier-1 vital organs scored; 7 tier-2 reference tissues shown; all 68 columns carried in the payload |
| **GSE73514** | Murine RIP1-Tag2 stages | 22 | GEO (GPL6246) | Stages: Normal Islet 3, Hyperplastic Islet 3, Angiogenic Islet 3, Insulinoma Tumor 5, Met-Like Primary / Liver Met 8 |
| **GSE73339** | Human progression reference | 29 | GEO (GPL6244, Homo sapiens) | 20 primary, 9 metastasis. GEO annotates this series as human, so it is used as human primary to metastasis reference, not as murine data |
| **UniProtKB** | Protein topology and orthologs | 56 records | UniProt REST | 28 human + 28 mouse; topological domain coordinates for ectodomain identity |
| **NIH IEDB** | T-cell assay training set | 126,289 assays | IEDB `tcell_search` | Human, MHC class I; 74,323 clean 8 to 11-mers, 51,770 sequence-allele pairs, 30,934 unique peptides after majority vote |
| **AlphaFold DB** | SSTR2 structure | 1 model | AF-P30874-F1 (v6) | 369 C-alpha atoms + pLDDT for the 3D view and solvent accessibility |
| **RCSB PDB** | Experimental SSTR2 | 1 structure | 7XNA chain A | Kabsch superposition onto the AlphaFold model |
| **HPA** | Protein-level cross-check | 28 genes | Human Protein Atlas gene JSON | Protein tissue specificity, distribution, expression cluster |
| **AFND via IEDB** | HLA frequencies | 5 populations | IEDB Population Coverage 3.0.2 package | World, Europe, Asian, Black, Hispanic genotype frequencies |
| **Swiss-Prot** | Human proteome uniqueness | 20,429 proteins | UniProt reviewed human FASTA | Central 9-mer scan per peptide, excluding the peptide own gene |

## Methods in detail

### Surfaceome safety and first-in-human window

- **Therapeutic Window Score (TWS)** for each of 28 panel genes and each tumour cohort:

```text
RawWindow       = median_tumour - 1.25 * max(Tier1 vital organ) - 0.35 * mean(Tier1 vital organ)
window_norm     = clip(RawWindow / 6, 0, 1)
TWS             = 100 * (0.60 * window_norm + 0.30 * pct_positive / 100 + 0.10 * has_ectodomain)
risk_flag       = HIGH_OFF_TUMOR_RISK if max(Tier1) > 4.5, MODERATE_CAUTION if 2.5 to 4.5, else CLEAN_VITAL_WINDOW
```

- **Tier-1 vital organs** (9): heart left ventricle, heart atrial appendage, lung, liver, kidney cortex, brain cortex, brain cerebellum, whole blood, aorta. **Tier-2 reference** (7): pancreas, terminal ileum, colon, stomach, pituitary, adrenal gland, skin.
- **Replication**: Spearman rho = 0.7275 across the 28 genes between GSE98894 PanNET and GSE118014 (p = 1.15e-5).
- **Weight playground**: sliders for the three weights, rescaled to 100%; recomputes TWS for the chosen cohort, draws the top 14 and prints the rank correlation with the shipped order (1.00 at 60 / 30 / 10).
- **Primary to metastasis switch**: PanNET primary (n = 83) vs metastasis (n = 30) median log2 per gene; red dot means higher in metastases, teal means lost.
- **HPA protein cross-check**: protein tissue specificity and expression cluster listed beside the RNA call for each gene; two genes (MICA, TGFB1) are not annotated at protein level and are shown as "Not annotated".
- **Gut caveat**: the vital-organ window uses the nine tier-1 organs only. Normal gut from GTEx tier-2 is reported separately: the scorecard carries a "Gut max" column (highest of ileum, colon, stomach) with a GI risk badge above 5.0 log2, and the insight cards and conclusion state that CDH17 (colon 7.17, ileum 6.89 log2) and CEACAM5 (colon 7.91, ileum 5.13) carry on-target GI risk despite clean vital-organ windows.
- **Replication nuance**: the 28-gene rank correlation with GSE118014 is 0.7275, but in GSE118014 itself CHGA ranks first (58.3) and CDH17 falls to 8th (38.1, 48.5% positive), so the identity of the top target is cohort-sensitive.

### NK synapse signature

- **Same cohort, same expression matrix**: the 212 GSE98894 tumours read at the genes an NK cell responds to: activating ligands MICA, MICB, ULBP1, PVR, NECTIN2; brakes HLA-E, CD47; TGFB1 and IL15.
- **Scores per tumour**: activation = mean log2 of the five activating ligands; brake = mean log2 of HLA-E, CD47 and TGFB1; NK balance = activation minus brake. Median across 212 tumours is -1.13 log2 (IQR -1.41 to -0.83): brakes dominate on average.
- **Data honesty**: MICA, MICB and HLA-E read zero in GSE98894, so they are flagged as not quantified in this cohort rather than as absent biology. The activation score is carried by PVR, NECTIN2 and ULBP1; the brake by CD47 and TGFB1.
- **Co-expression**: Spearman rho of the 16 CAR targets across 212 tumours, plus the co-positive fraction (share of tumours with both genes above 3.0 log2). The CAR target with the highest rank correlation with the NK balance is SSTR2 (+0.25), the lowest ROR1 (-0.32); all |rho| are below 0.35 and reported as hypothesis-generating.

### RIP1-Tag2 to human PanNET bridge

- **Murine cohort**: GSE73514, 22 staged samples; probe to gene mapping picks the highest-mean probe per gene.
- **Ectodomain identity**: UniProtKB Topological domain segments described as Extracellular are concatenated per protein; human and mouse ectodomains are aligned globally (BLOSUM62, gap open -10, extend -0.5) and identity is exact matches over alignment columns.
- **SSTR2 domain discovery** (human P30874 vs mouse P30875, positional identity):

| Domain | Residues | Human-mouse identity |
| :--- | :--- | ---: |
| ECD1 | 1-43 | 67.4% |
| ECL1 | 104-118 | **100.0%** |
| ECL2 | 182-207 | **100.0%** |
| ECL3 | 279-288 | 90.0% |
| Whole ectodomain | all extracellular segments | 84.0% |

  The whole ectodomain is just under the 85% rule, so SSTR2 is flagged "Requires Murine Surrogate scFv" for the full ectodomain, while the 100% ECL1 and ECL2 loops identify the loop-directed cross-reactive scFv route.
- **Verdict rules**: Cross-Reactive scFv Candidate (ectodomain identity >= 85%, expressed in both species, RIP1-Tag2 insulinoma median > 5.0 log2), Requires Murine Surrogate scFv (expressed in both species, identity < 85% or not computable), NSG Human Xenograft Only (absent or low in human PanNET / RIP1-Tag2 or missing ortholog), Reference (not a CAR target).
- **Verdicts**: 7 cross-reactive (NCAM1, SEZ6, GPC3, L1CAM, EPHA2, ROR1, FOLH1), 4 mouse surrogate needed (SSTR2, SSTR5, CDH17, CD276), 5 xenograft only (DLL3, GPC2, TACSTD2, CEACAM5, GFRA4), 12 reference genes.
- **Array honesty and species alert**: mouse NKG2D ligands (Raet1e, H60a, Ulbp1) and H2-T23 are not on GPL6246, so those rows are left blank rather than imputed. A visible callout explains the MICA/MICB to Raet1e/H60a divergence and points to PVR, Nectin2 and qPCR for a RIP1-Tag2 experiment. Each bridge card also carries the tumour-vs-normal-islet log2 fold change (for example SSTR2 -0.41).

### NET-EpiRank peptide ranker

- **Candidate library**: 16,134 windows (8, 9, 10 and 11-mers) from seven antigens. 1,442 unique SSTR2 records are stored in full and the payload stores the top 60 peptides per gene (420 records), giving 1,862 scored records and 1,802 unique sequences. Each window is tagged from UniProt topology as `Strict_Extracellular`, `Juxtamembrane_Extended_ECD` (+/-5 aa into the membrane) or `Transmembrane_Intracellular`.

| Antigen | Windows | | Length | Windows | | Domain | Windows |
| :--- | ---: | :--- | :--- | ---: | :--- | :--- | ---: |
| SEZ6 | 3,942 | | 8 | 4,044 | | Strict extracellular | 10,408 |
| CDH17 | 3,294 | | 9 | 4,037 | | Juxtamembrane +/-5 | 756 |
| DLL3 | 2,438 | | 10 | 4,030 | | TM / intracellular | 4,970 |
| INSM1 | 2,006 | | 11 | 4,023 | | **Total** | **16,134** |
| CHGA | 1,794 | | | | | | |
| SSTR2 | 1,442 | | | | | | |
| SYP | 1,218 | | | | | | |

- **MHCflurry 2.1.2** presentation prediction for every window against 12 HLA class-I alleles (A*01:01, A*02:01, A*03:01, A*11:01, A*24:02, B*07:02, B*08:01, B*15:01, B*27:05, B*35:01, B*40:01, C*07:02): affinity (nM), processing score and presentation percentile. Empty flanks are used (synthetic windows).
- **ESM-2 (650M) TCR-immunogenicity head** trained from scratch on NIH IEDB human MHC class-I T-cell assays:
  - 126,289 human class-I assays fetched; 74,323 clean 8 to 11-mers (standard 20 AA); 51,770 sequence-allele pairs after majority vote; 30,934 unique peptides (38.4% positive) after sequence-level majority vote and dropping ambiguous ties.
  - Features: ESM-2 mean-pooled full-peptide embedding (1280), central TCR-bulge P4 to P(L-1) mean embedding (1280), max-pooled embedding (1280), 8 physicochemical features, 646 sequence descriptors (positional one-hot, length, composition, dipeptides).
  - Head A: StandardScaler -> PCA(256) -> LightGBM on PCA + descriptors. Head B: StandardScaler -> MLP 768-192 (BatchNorm, GELU, dropout) on GPU. Equal-weight blend.
  - Validation: 5-fold GroupKFold grouped by the central 5-mer `seq[2:7]` so near-identical peptides never cross folds.
- **NET-EpiRank score (0 to 100)**: `100 * (0.45 * presentation_term + 0.35 * p_tcr_ESM2 + 0.20 * HLA_promiscuity_fraction)`, where `presentation_term = 1 - clip(best_presentation_percentile / 2.0, 0, 1)` and promiscuity is the fraction of the 12 HLA alleles with affinity < 500 nM.
- **Filterable peptide table**: all 1,862 records; filters for domain (strict extracellular 443), length and any of the 12 HLA alleles under 500 nM (strict + 9-mer + HLA-A*02:01 leaves 25 peptides); top 60 by EpiRank shown with match counts.
- **Live scorer**: `POST /api/score-peptide` returns exact precomputed MHCflurry + ESM-2 values for library peptides, otherwise the learned allele anchor-frequency model and TCR-contact biophysics; the same fallback runs client-side if the API is unreachable (for example on the static mirror).

### Population coverage

The IEDB Population Coverage 3.0.2 algorithm (Bui et al. 2006) applied to the AFND genotype frequencies shipped in that standalone package, run locally (not on IEDB servers). A peptide restricts an allele when its predicted IC50 is under 500 nM; loci are combined by genotype-pair enumeration and convolution.

| Peptide set | World | Europe | Asian | Black | Hispanic |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Top 20 library peptides | 86.1% | 92.8% | 70.1% | 57.5% | 82.0% |
| Top 10 SSTR2 peptides | 79.3% | 86.9% | 61.5% | 51.8% | 77.2% |

The lower coverage in Black populations is a property of the 12-allele panel (weighted toward common European alleles), stated rather than hidden.

### Human proteome uniqueness and IEDB overlap

- **Proteome scan**: each library peptide's central 9-mer (or the 8-mer itself) was searched against all 20,429 reviewed human proteins (UniProtKB Swiss-Prot), excluding proteins from the peptide's own gene. 1,651 of 1,802 unique peptides (91.6%) have no other human carrier; the distribution is 0: 1,651, 1: 104, 2: 31, 3: 14, 4: 2.
- **IEDB overlap flag**: only 6 of the 16,129 unique library peptides appear in the clean IEDB training data (3 positive, 3 negative); 3 of the 1,802 unique library peptides. Most of the library has never been assayed, which is both an opportunity and a limitation.

### Structure extras

- **Relative solvent accessibility**: Shrake-Rupley on the AlphaFold SSTR2 model, normalised by the maximum accessibility of each amino acid (Tien et al.); mean RSA 0.334 over 369 residues. Shown as the "Accessibility" 3D mode and as a per-residue value in the residue card.
- **Experimental superposition**: Kabsch alignment of 7XNA chain A C-alpha atoms onto the AlphaFold model: 293 shared residues, C-alpha RMSD 3.42 A. 286 of them fall within 6 A of the model trace and are drawn in the "7XNA fit" overlay; residues far from the trace (such as the ICL3 loop) are hidden rather than forced into the picture.

## Results at a glance

- **Safety**: CDH17 leads the PanNET Therapeutic Window Score (67.5; 65% of tumours positive, highest vital organ 0.39 log2). Only 5 of 28 genes stay in the clean tier (CDH17, GPC2, CEACAM5, GFRA4, FOLH1), 6 are moderate caution and 17 are high off-tumour risk. Gut caveat: CDH17 and CEACAM5 read high in normal intestine (colon 7.2 and 7.9 log2, GTEx tier-2), an on-target GI risk the vital-organ window does not capture; the ranking replicates at rho 0.73, but in GSE118014 CHGA leads and CDH17 is 8th.
- **Metastasis shift**: FOLH1 gains most in metastases (+1.33 log2), SSTR2 loses most (-0.78 log2) in the PanNET primary vs metastasis comparison.
- **Bridge**: 7 of 16 CAR-NK targets can use one cross-reactive binder; SSTR2 is the instructive exception (whole ectodomain 84.0%, ECL1 and ECL2 100.0%).
- **NK synapse**: median NK balance -1.13 log2; PVR and NECTIN2 positive in essentially all tumours, CD47 and TGFB1 high; the MICA, MICB and HLA-E rows read zero in this cohort.
- **Vaccine**: best peptide overall KANPPAVTF (CDH17 52-60, EpiRank 82.3, HLA-C*07:02 at 36.4 nM); best SSTR2 peptide GRSSCTINW (ECL2 189-197, EpiRank 73.1, HLA-B*27:05 at 116.9 nM, 100% mouse identical).
- **Population coverage**: top 20 peptides cover 86.1% of the World panel (Europe 92.8%, Black 57.5%).
- **Model**: out-of-fold AUROC 0.7035, PR-AUC 0.6124, calibration ECE 0.0744, shuffled-label control 0.5068. Retraining under a 7-mer grouping key gives 0.7093 (delta +0.0058), so the result does not hinge on the central 5-mer key.

## Validation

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
| Fold-grouping sensitivity: blend AUROC under 7-mer groups (seq[1:7]) | 0.7093 (vs 0.7035 central 5-mer; delta +0.0058) |

Robustness artifacts: 20,000 Dirichlet weight draws around 45 / 35 / 20 (weight-sensitivity and leave-one-out charts in chapter 06), component correlation matrix, and the top-20 membership stability list. `modal_sensitivity.py` repeats the training with the same data, embeddings and heads but groups folds by a 7-mer key (`seq[1:7]`): the 5-mer run reproduces the shipped 0.7035 exactly, and the 7-mer run gives 0.7093 (LightGBM 0.6931, MLP 0.6924), so the shifted-duplicate critique lands within 0.01 AUROC.

## Compute ledger

Four real compute runs and one local script back the page. None of them is a biological experiment; all are reproducible with one command.

1. **`modal_pipeline.py --steps A,B,C`** (CPU + L4 GPU): parsed the expression cohorts and the RIP1-Tag2 bridge; trained the ESM-2 head on 30,934 IEDB peptides (out-of-fold AUROC 0.7035), bootstrapped the AUROC (2,000 resamples, 95% CI 0.6976 to 0.7091), retrained the same LightGBM head on shuffled labels (control 0.5068) and rescored 16,134 candidate peptides with MHCflurry 2.1.2.
2. **`modal_analysis.py`** (CPU, about 1 s): 20,000 Dirichlet weight draws recompute NET-EpiRank for the payload peptides; reports top-20 membership frequency, rank intervals, leave-one-component-out correlations, expected calibration error and the component correlation matrix.
3. **`modal_enrich.py`** (CPU, 7.3 s): recomputes the NK synapse artifact from the raw GSE98894 counts (212 tumours, per-sample scores, 16 x 16 co-expression and co-positivity, per-cohort panel), the library tables (length by gene, per-allele binder counts, IEDB overlap) and the structure extras (RSA, 7XNA Kabsch fit).
4. **`modal_sensitivity.py`** (L4 GPU, 5.0 min): rebuilt the 30,934-peptide training set, re-embedded it with ESM-2, and retrained the same heads under two GroupKFold keys: central 5-mer reproduces 0.7035 exactly (LightGBM 0.6920, MLP 0.6855) and 7-mer gives 0.7093 (delta +0.0058).
5. **`compute_local_enrich.py`** (local CPU, under a minute after downloads): population coverage from the IEDB Population Coverage package and the central-core scan against the reviewed human proteome.
6. **`modal_serve.py`**: FastAPI app serving the static site plus `POST /api/score-peptide` (exact lookup for library peptides, anchor + chemistry fallback otherwise), 60 s scale-down, up to 3 containers.

Google Colab is not needed: the GPU training fits a Modal L4 job and the analysis is a 1-second CPU job, both already wired.

## Reproduce

```bash
# 1. Pipeline (A ~35 s, B ~12 min on L4, C ~5 min CPU): writes artifacts to the Modal volume
modal volume create net-immunoatlas-vol
modal run modal_pipeline.py

# 2. Pull artifacts locally
modal volume get net-immunoatlas-vol surfaceome_safety.json web/data/surfaceome_safety.json --force
modal volume get net-immunoatlas-vol riptag2_bridge.json web/data/riptag2_bridge.json --force
modal volume get net-immunoatlas-vol sstr2_epirank.json web/data/sstr2_epirank.json --force

# 3. Robustness job (reads the volume, writes analysis_robustness.json)
modal run modal_analysis.py
modal volume get net-immunoatlas-vol analysis_robustness.json web/data/analysis_robustness.json --force

# 4. Enrichment job (writes nk_synapse.json, enrich_tables.json, structure_extra.json)
modal run modal_enrich.py
for f in nk_synapse.json enrich_tables.json structure_extra.json; do
  modal volume get net-immunoatlas-vol $f web/data/$f --force
done

# 5. Local enrichment: download the IEDB Population Coverage 3.0.2 tarball from
#    downloads.iedb.org/tools/population/LATEST and extract it to <temp>/popcov, then:
python compute_local_enrich.py

# 5b. Fold-grouping sensitivity job (reads the volume IEDB cache, writes analysis_sensitivity.json)
modal run modal_sensitivity.py
modal volume get net-immunoatlas-vol analysis_sensitivity.json web/data/analysis_sensitivity.json --force

# 6. Rebuild the offline bundle (web/data/bundle.js)
python build_local_fallback.py

# 7. QA gate
python verify_build.py

# 8. Deploy the serverless app
modal deploy modal_serve.py
python verify_build.py --url https://<workspace>--net-immunoatlas-web.modal.run
```

Local preview without a server: open `web/index.html` (uses `data/bundle.js`). Local preview with the API: serve `web/` with any static server (for example `python -m http.server 8123` from `web/`); the scorer falls back client-side when `/api/score-peptide` is absent.

## Verification gate

`verify_build.py` asserts 133 static checks (137 with the live URL):

1. `surfaceome_safety.json`: 28 genes, PanNET n >= 110, siNET n >= 70, GSE118014 n == 33, >= 15 GTEx tissues, zero NaN/Infinity.
2. `riptag2_bridge.json`: 28 human-mouse pairs, all 5 stages per gene, SSTR2 ECL1 and ECL2 identity == 100.0%, zero NaN/Infinity.
3. `sstr2_epirank.json`: >= 100 scored SSTR2 peptides, 12 HLA alleles, 369-residue topology map, 12-allele affinities on every SSTR2 peptide, out-of-fold ROC-AUC >= 0.68, bootstrap CI brackets the AUROC, shuffled-label control within 0.45 to 0.55, zero NaN/Infinity.
4. `analysis_robustness.json`: 20,000 weight draws, 20-peptide stability list, leave-one-out for 3 ingredients, ECE in range, 4 x 4 component correlation, zero NaN/Infinity.
5. Enrichment artifacts: 212 NK samples, 16 CAR targets in the matrix, negative median NK balance; library length totals sum to 16,134 across 7 antigens with 12 per-allele rows; 369 RSA values, 200 to 293 overlay points, 7XNA RMSD under 5 A; 28 HPA genes; 20 top peptides with 5-population coverage in 0 to 100; 1,802 peptides scanned with at least 1,500 having no other carrier; the bundle carries all six enrichment keys; fold-grouping sensitivity: both schemes carry an AUROC in 0.6 to 0.8, the 7-mer run is within 0.02 of the 5-mer run, the 5-mer baseline reproduces 0.7035 within 0.005, and the bundle carries `analysis_sensitivity`.
6. HTML assets: eight steps (0 to 7), the NK chapter, all cards and chart mounts, CSV, quiz, matrix, scorecard and peptide-table controls, the three research lens links and the NK ligand species alert; three local JPEG figures (> 50 KB each), three credits with licence and source, the conceptual-study disclaimer, social share meta tags (og + twitter), the fold-grouping sensitivity card and an MIT LICENSE file.
7. Blind screening: zero case-insensitive matches for the first name or the personal domain in any project text file; zero em or en dashes in prose and code; the author line present; zero concrete modal.run deployment URLs in tracked text.
8. Syntax: `node --check web/app.js` and `web/scenes3d.js`; fold bundle sanity (369 C-alpha positions + pLDDT); Python compile of the Modal modules.
9. With `--url`: live page 200, `/api/health`, `POST /api/score-peptide` for `ALVHWPFGK`, and `/data/sstr2_epirank.json`.

A browser pass additionally verifies the rendered DOM (34 Plotly plots, both WebGL scenes, glossary, drawers with radar and badges, cohort switch, 3D toggle and protein colour modes, weight playground, quiz scoring, CSV handlers, sortable scorecard, filterable peptide table, zero unresolved "?" buttons) and the offline `file://` path (33 plots, 2 canvases, 8 sections).

## Repository layout

```text
net-immunoatlas/
├── modal_pipeline.py        # Function A (CPU expression + bridge), B (L4 ESM-2 head + CI + control), C (MHCflurry)
├── modal_analysis.py        # robustness job: weight Monte-Carlo, leave-one-out, ECE, component correlation
├── modal_enrich.py          # NK synapse scores, library tables, RSA + 7XNA superposition
├── modal_sensitivity.py     # L4: fold-grouping sensitivity (central 5-mer vs 7-mer GroupKFold)
├── modal_serve.py           # FastAPI static app + POST /api/score-peptide on modal.run
├── compute_local_enrich.py  # local: population coverage (IEDB algorithm) + human proteome uniqueness
├── build_local_fallback.py  # writes web/data/bundle.js for offline / GitHub Pages use
├── verify_build.py          # automated QA gate (JSON schema, blind-CV grep, JS syntax, optional live URL)
├── README.md
├── LICENSE                  # MIT licence (code and generated artifacts)
├── docs/
│   └── architecture.svg     # data flow diagram embedded above
└── web/
    ├── index.html           # eight-step path: hero, 00 intro, 01 safety, 02 NK synapse, 03 mouse, 04 vaccine, 05 validation, 06 methods, 07 conclusion
    ├── styles.css           # design system v5 (paper, ink, signal blue; Space Grotesk / DM Sans / IBM Plex Mono)
    ├── app.js               # 34 Plotly charts (incl. five Sankeys), drawers, radar, quiz, CSV export, glossary, live scorer, scroll-spy
    ├── scenes3d.js          # three.js scenes: SSTR2 fold viewer (4 modes) + 3D gene window
    ├── preview*.png         # 17 screenshots captured from the running site (used in this README)
    ├── img/                 # downloaded, credited photographs (no hot-linking)
    ├── vendor/
    │   ├── plotly-2.35.2.min.js
    │   ├── three.min.js     # three.js r147 (classic build)
    │   └── OrbitControls.js # examples/js orbit controls for r147
    └── data/
        ├── surfaceome_safety.json
        ├── riptag2_bridge.json
        ├── sstr2_epirank.json
        ├── analysis_robustness.json   # from modal_analysis.py
        ├── nk_synapse.json            # 212-tumour NK synapse artifact (modal_enrich.py)
        ├── enrich_tables.json         # length tables, per-allele binder counts, IEDB overlap (modal_enrich.py)
        ├── structure_extra.json       # RSA per residue + 7XNA Kabsch overlay (modal_enrich.py)
        ├── hpa_protein.json           # HPA protein-evidence summaries for the 28 genes
        ├── population_coverage.json   # IEDB algorithm on AFND frequencies (compute_local_enrich.py)
        ├── proteome_uniqueness.json   # central 9-mer scan against 20,429 reviewed human proteins
        ├── analysis_sensitivity.json  # fold-grouping sensitivity (modal_sensitivity.py)
        ├── image_credits.json         # author, licence and source per photograph
        ├── bundle.js                  # offline bundle of the JSON artifacts
        ├── sstr2_af.pdb               # AlphaFold DB AF-P30874-F1 model v6 (source of the C-alpha coordinates)
        └── sstr2_fold.js              # 369 C-alpha positions + pLDDT for the 3D viewer
```

### Figure credits

- `web/img/islet_immunostaining.jpg` - "Human pancreatic islet", Afferent, Wikimedia Commons, CC BY-SA 3.0.
- `web/img/net_chromogranin.jpg` - "Gastric neuroendocrine tumor (chromogranin), intermed. mag", CoRus13, Wikimedia Commons, CC BY-SA 4.0.
- `web/img/net_synaptophysin.jpg` - "Gastric neuroendocrine tumor - synaptophysin, intermed. mag", CoRus13, Wikimedia Commons, CC BY-SA 4.0.

## Data provenance and corrections

- **GSE98894** (Alvarez and Califano, Nat Genet 2018): 212 GEP-NET tumours. Observed subtype counts are PanNET 113, siNET 81, rNET 18 (a commonly quoted 116 / 81 / 48 breakdown does not match the series matrix). Counts are raw counts per sample; converted to log2(CPM+1) with library size = total sample counts.
- **GSE118014**: 33 PanNET log2 TPM samples (MEN1 / DAXX / ATRX annotated, all tumours). NECTIN2 is stored under the legacy symbol PVRL2 and is mapped.
- **GTEx v10** median TPM file: 68 tissue columns in the file (not 54), including cultured cells and sub-tissue dissections; all are carried in the payload, 16 curated tissues are shown in the heatmap.
- **GSE73514**: 22 staged RIP1-Tag2 mouse samples on GPL6246. Probe to gene mapping picks the highest-mean probe per gene.
- **GSE73339**: 29 human PanNET samples on GPL6244 (GEO organism Homo sapiens). Used for the human primary versus metastasis chart, not as mouse data.
- **UniProtKB REST**: 56 records (28 human + 28 mouse). SSTR2 extracellular segments match UniProt topology exactly: 1-43, 104-118, 182-207, 279-288.
- **NIH IEDB** (`tcell_search`): human, MHC class I, ordered by `linear_sequence.asc` with `Prefer: count=exact` paging at 10,000 rows per request.

## Limitations

- **All in silico.** No peptide, binder or vaccine concept here has been tested at the bench; the rankings are hypotheses ranked for the bench. The 0.7035 out-of-fold AUROC is useful triage, not clinical accuracy.
- **Bulk tumour RNA.** Expression medians come from bulk GEP-NET and GTEx tissue, so a target could be specific to the endocrine compartment and still look clean or risky at tissue level.
- **Cohort gaps.** MICA, MICB and HLA-E are not quantified in GSE98894; mouse NKG2D ligands and H2-T23 are absent from the GPL6246 array; MICA and TGFB1 are not annotated at protein level in HPA.
- **Predictions, not assays.** MHCflurry runs with empty flanks and ESM-2 pTCR is trained on IEDB qualitative assays; the fallback scorer for non-library peptides is a motif and chemistry approximation (labelled as such in the page).
- **Gut caveat is not in the TWS.** The score uses tier-1 vital organs only; GI tier-2 expression is carried as a separate scorecard column and in the insight cards, so CDH17 and CEACAM5 can top the TWS while still carrying on-target GI risk.
- **Fold grouping.** The shipped CV groups by the central 5-mer; a 7-mer grouping re-run gives 0.7093 vs 0.7035 (delta +0.0058), which answers the shifted-duplicate critique for that key but does not rule out every possible non-contiguous similarity.
- **Panel composition.** The 12 HLA alleles are weighted toward common European alleles, which is why Black population coverage is 57.5%; the population coverage calculation assumes independent loci and uses the AFND frequencies bundled with the IEDB package.
- **Proteome uniqueness is a core scan.** It checks the central 9-mer (or 8-mer) for exact matches, not full-peptide homology or 3D epitope mimicry.
- **Structure.** AlphaFold is a prediction; the 7XNA superposition (3.42 A C-alpha RMSD over 293 residues) diverges most in the ICL3 loop, which is hidden from the 3D overlay.
- **Not a medical device.** No clinical guidance, no patient data, no treatment recommendations.

## Citation

```bibtex
@misc{abdelaal2026netimmunoatlas,
  author       = {Abdelaal, A. Z.},
  title        = {{NET-ImmunoAtlas}: integrative surfaceome safety, {RIP1-Tag2} cross-species translation and {SSTR2} peptide-{MHC} immunogenicity atlas for neuroendocrine tumours},
  year         = {2026},
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/DrGM87/net-immunoatlas}},
  note         = {Conceptual in-silico study; not a wet-lab trial}
}
```

Plain text: Abdelaal AZ. NET-ImmunoAtlas: integrative surfaceome safety, RIP1-Tag2 cross-species translation and SSTR2 peptide-MHC immunogenicity atlas for neuroendocrine tumours. 2026. https://github.com/DrGM87/net-immunoatlas

## Attribution, licence and figure credits

Code and generated artifacts: A. Z. Abdelaal, MBBCh, PGD (github.com/DrGM87). Public data remain subject to the source terms of NCBI GEO, GTEx, UniProtKB, RCSB PDB, AlphaFold DB, Human Protein Atlas, NIH IEDB and AFND. Code licence: MIT (see `LICENSE`); public data remain under their source terms. Research prototype only; not for clinical use. Third-party figure credits are listed under "Figure credits" above and in `web/data/image_credits.json`.
