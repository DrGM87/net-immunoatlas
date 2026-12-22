# NET-ImmunoAtlas v2.1 Audit

**Audit target:** `C:\Users\MSI\Desktop\projects\net-immunoatlas\web\index.html` (the built platform that expanded the original blueprint with extra suggestions: NK synapse chapter, 3D SSTR2 viewer, robustness job, HPA cross-check, population coverage, proteome uniqueness, live scorer).
**Live mirrors tested:**
- Static mirror (GitHub Pages): `https://drgm87.github.io/net-immunoatlas/`
- Serverless API (Modal): `https://<workspace>--net-immunoatlas-web.modal.run`
**Audit date:** 2026-12-21 (the workspace slug in this file is written as `<workspace>` so the audit itself passes the repo blind-CV grep; the real slug is printed by `modal app list`)
**Method:** ran `verify_build.py` (static + live), cross-checked every headline number in the page against `web/data/*.json`, opened the live mirror in a headless browser (DOM counts, link scan, scorer run, 390 px mobile pass), read five stored screenshots plus one live capture, checked git history and gitignore.
**Verdict:** **124/124 static gates pass, 128/128 live gates pass, every headline number matches the JSON artifacts.** One P0 blocker (the Modal workspace slug carries the first name), five P1 scientific-honesty fixes, nine P2 polish fixes.

---

## 0. One-table verdict

| Area | Result | Evidence |
| :--- | :--- | :--- |
| Static gate suite | **PASS 124/124** | `verify_build.py` output |
| Live gate suite (Modal) | **PASS 128/128** | `verify_build.py --url https://<workspace>--net-immunoatlas-web.modal.run` |
| GitHub Pages mirror | **PASS** | `/web/` returns 200, 78,901 bytes, byte-identical to local `web/index.html` |
| Modal `/api/health` | **PASS** | 200 in 4.3 s, `n_precomputed_peptides: 16134`, 12-allele panel present |
| Modal `POST /api/score-peptide` | **PASS** | 200 in 0.84 s, exact precomputed lookup for `ALVHWPFGK` |
| Client-side scorer fallback (static mirror) | **PASS** | `GRSSCTINW` returns 73.1 without any API call |
| Headline numbers vs JSON | **PASS (17/17)** | see section 2 |
| Rendered DOM on live mirror | **PASS** | 33 plot mounts, 99 SVG nodes, 2 WebGL canvases, 8 nav steps, 38 info notes all resolve |
| Blind-CV gate (files) | **PASS** | 0 hits of first name or personal domain across tracked files; git author `DrGM87` |
| Blind-CV gate (deployed URL) | **FAIL (P0)** | Modal URL starts `<workspace>--...` |
| Mobile 390 px | **PARTIAL (P2)** | 154 px horizontal overflow in the top bar, clipped by `overflow-x: hidden` |
| Share card (LinkedIn/Teams unfurl) | **MISSING (P2)** | 0 `og:` and 0 `twitter:` meta tags |

---

## 1. What was audited and how (re-runnable)

```bash
cd C:\Users\MSI\Desktop\projects\net-immunoatlas

# 1. Static gates (JSON integrity, blind-CV grep, dash gate, JS syntax, HTML assets)
python verify_build.py

# 2. Live gates (adds 4 HTTP checks against the deployed Modal app)
python verify_build.py --url https://<workspace>--net-immunoatlas-web.modal.run

# 3. Direct live probes
curl -s https://<workspace>--net-immunoatlas-web.modal.run/api/health
curl -s -X POST https://<workspace>--net-immunoatlas-web.modal.run/api/score-peptide \
  -H "Content-Type: application/json" -d '{"sequence":"ALVHWPFGK","allele":"HLA-A*02:01"}'
curl -s -o /dev/null -w "%{http_code} %{size_download}\n" https://drgm87.github.io/net-immunoatlas/web/

# 4. JS syntax
node --check web/app.js
node --check web/scenes3d.js
```

Observed outputs: `124/124 assertions passed / ALL GATES PASSED` (static), `128/128 assertions passed / ALL GATES PASSED` (live), `node --check` exit 0 on both files.

---

## 2. Claim-by-claim number check (all PASS)

| Claim in the page or README | Artifact and path | Measured | Status |
| :--- | :--- | :--- | :---: |
| 212 GEP-NET: PanNET 113, siNET 81, rNET 18 | `surfaceome_safety.json` `meta.cohort_n` | 113, 81, 18, total 212 | PASS |
| GTEx v10: 68 tissue columns, 9 tier-1 vital organs | `meta.cohort_n` | 68, 9 | PASS |
| Replication n=33, Spearman 0.7275, p=1.15e-5 | `meta.replication` | 0.7275, 1.153e-5 | PASS |
| CDH17 PanNET TWS 67.5, 64.6% positive, vital max 0.39 | `genes[CDH17].tws.PanNET` | 67.54, 64.6, 0.393 (Artery_Aorta) | PASS |
| Clean / moderate / high = 5 / 6 / 17 | `tws.PanNET.risk_flag` counts | 5 / 6 / 17 | PASS |
| Bridge verdicts 7 / 4 / 5 / 12 | `riptag2_bridge.json` `genes[].verdict` | 7 cross-reactive, 4 surrogate, 5 xenograft, 12 reference | PASS |
| SSTR2 domain identity: ECD1 67.4, ECL1 100, ECL2 100, ECL3 90 | `sstr2.domains` | 67.44, 100.0, 100.0, 90.0 | PASS |
| Top peptide KANPPAVTF (CDH17 52-60) EpiRank 82.3 | `peptides` | 82.29, start 52, Strict_Extracellular | PASS |
| Top SSTR2 peptide GRSSCTINW (ECL2 189-197) EpiRank 73.1 | `sstr2_peptides` | 73.13, start 189 | PASS |
| Out-of-fold AUROC 0.7035, CI 0.6976 to 0.7091, control 0.5068 | `validation` | 0.7035, [0.6976, 0.7091], 0.5068 | PASS |
| NK balance median -1.13 (IQR -1.41 to -0.83) | `nk_synapse.json` `fitness_by_cohort.ALL` | -1.131 (-1.405 to -0.828) | PASS |
| Weighted calibration error 0.0744 | `analysis_robustness.json` | 0.0744 | PASS |
| 16,134 windows, 1,862 shipped records, 1,802 unique | `enrich_tables.json` + `sstr2_epirank.json` | 16,134; 420 + 1,442 = 1,862 | PASS |
| Population coverage: World 86.1, Europe 92.8, Black 57.5 | `population_coverage.json` | 86.1 / 92.8 / 57.5 | PASS |
| Proteome uniqueness 1,651 of 1,802 (91.6%) in 20,429 proteins | `proteome_uniqueness.json` | 1,651 / 1,802 | PASS |
| 33 charts, 5 Sankeys, 8-step path, 38 info notes | `web/index.html` + `web/app.js` + live DOM | 33 `.plot`, 5 sankey traces, 8 steps, 38 notes, 0 unresolved | PASS |
| 16 screenshots in `web/` | `ls web/preview*.png` | 16 | PASS |

---

## 3. Live deployment audit

### 3.1 GitHub Pages mirror (use this one on the CV)
- Root `https://drgm87.github.io/net-immunoatlas/` returns 200, 1,059 bytes (meta-refresh shell that forwards to `web/`).
- `https://drgm87.github.io/net-immunoatlas/web/` returns 200, 78,901 bytes, identical size to local `web/index.html`.
- Data files served: `surfaceome_safety.json` 200 (72,639 bytes), `sstr2_epirank.json` 200 (1,052,956 bytes).
- Live DOM: 33 plots, 99 Plotly SVG nodes, 2 WebGL canvases, 8 nav links, 38 info buttons all resolving, 3 presets, scorer runs locally. Test: `GRSSCTINW` -> 73.1 (Presentation +41.0, ESM-2 pTCR +28.9, Promiscuity +3.3), SSTR2 189-197, mouse 100%.
- Images: three local JPEGs, lazy-loaded; `islet_immunostaining.jpg` 410 KB decoded on first view.

### 3.2 Modal deployment (state on 2026-12-21 13:27 AST)
- `modal app list` shows a workspace slug starting with the first name (`<workspace>`, printed by `modal app list`), app `net-immunoatlas`, state `deployed`.
- `GET /api/health`: 200, 4.3 s (cold include), body has `author: A. Z. Abdelaal, MBBCh, PGD`, `repo: github.com/DrGM87/net-immunoatlas`, `n_precomputed_peptides: 16134`.
- `POST /api/score-peptide` with `ALVHWPFGK` / `HLA-A*02:01`: 200, 0.84 s, `method: precomputed_mhcflurry_esm2`, matched `SSTR2 104-112`, `Strict_Extracellular`, EpiRank 54.61, `best_allele HLA-A*11:01` 30.1 nM, `mouse_identity_pct 100.0`.
- Scaling matches the design: `scaledown_window=60`, so idle cost is 0 containers.

### 3.3 Page weight
- Transfer over the wire (gzip): 10 resources, **2,159 KB** total. Breakdown: `plotly-2.35.2.min.js` 1,315 KB, `islet_immunostaining.jpg` 410 KB, `bundle.js` 214 KB, `three.min.js` 151 KB, `app.js` 42 KB, `styles.css` 10 KB, others under 10 KB.
- Raw repo sizes: Plotly 4.56 MB, `bundle.js` 1.26 MB, `three.min.js` 0.61 MB, `index.html` 78.9 KB.
- Acceptable on desktop (first paint under 2 s observed). Slow on 3G; see P2-9.

---

## 4. P0 blockers: fix before pasting any link into a dIscOverNET CV or form

### P0-1. The Modal URL contains the first name
- **Measured:** the default Modal workspace slug contains the first name (`<workspace>`, visible in `modal app list`), so the deployed URL is `https://<workspace>--net-immunoatlas-web.modal.run`. The site files are clean (0 hits); the URL itself is not.
- **Why it matters:** DC3, DC4 and DC6 require a CV and application form showing **last name only (`ABDELAAL`)** for blind screening. A link containing the first name defeats that screen in one click.
- **Fix A (zero code, recommended):** cite only these two blind-safe URLs in all three CVs, form answers and emails:
  - `https://drgm87.github.io/net-immunoatlas/`
  - `https://github.com/DrGM87/net-immunoatlas`
  Do not paste the `--modal.run` URL anywhere in the application pack.
- **Fix B (if a Modal link is wanted):** create or switch to a Modal workspace named `drgm87` (for example `modal workspace create drgm87` or rename the current one), redeploy `modal_serve.py`, and confirm `modal app list` shows the new prefix. Re-run `verify_build.py --url <new>`.
- **Note:** `/api/docs` in the page footer points to `/api/docs` relative, which only resolves on the Modal host (see P2-3). Keeping the Modal app alive but unlinked is fine; it costs nothing while scaled to zero.

### P0-2. Local `logs/` folder contains the first name
- **Measured:** 4 matches of the first name in `logs/enrich.log` and `logs/pipeline_BC_v2.log`. Both are gitignored, not tracked, not pushed (checked `git ls-files` and `.gitignore`).
- **Fix:** never zip or share the working folder as-is; delete or scrub the two log files before sending anything to a supervisor or attaching a zip to an email. The repo on GitHub is clean.

---

## 5. P1 scientific-honesty findings (fix before a supervisor reads the page)

### P1-1. "CDH17 is the cleanest window" hides high normal gut expression
- **Measured:** `surfaceome_safety.json` CDH17 tier-1 max 0.39 log2 TPM (aorta) but tier-2 **Small_Intestine_Terminal_Ileum 6.9** and **Colon_Transverse 7.2**. CEACAM5 shows the same pattern (5.1 and 7.9). Both are in the shipped payload, so a supervisor can read them straight from the heatmap or JSON.
- **Risk:** CDH17 is a gut-epithelial adhesion protein. Calling it "the cleanest window in PanNET" while colon reads 7.2 in the same file is a one-glance catch for a NET or GI-oncology supervisor.
- **Fix (3 small edits):**
  1. Conclusion card `01 Safety`: change the heading to "CDH17 has the widest vital-organ window in PanNET (with a gut caveat)".
  2. In the safety insights row add: "CDH17 and CEACAM5 read high in normal gut (ileum 6.9, colon 7.2 log2 TPM, GTEx tier-2), so a CDH17 CAR-NK carries an on-target GI risk even with a clean vital-organ window."
  3. Optional: add a gut column or a `GI_CAUTION` badge on the scorecard for any gene whose top tier-2 tissue exceeds 5.0.

### P1-2. "Replicates in GSE118014 (rho 0.73)" hides that CDH17 drops to rank 8
- **Measured:** the 28-gene rank correlation is 0.7275 (true). In GSE118014 itself, however, **CHGA is first at 58.3** and **CDH17 falls to rank 8 with TWS 38.1 and 48.5% positive** (versus 64.6% in GSE98894). Three genes sit at the 40.0 floor in that cohort.
- **Risk:** the insight card "0.73 Spearman replication of the target ranking in an independent 33-tumour cohort" reads as if CDH17 replicated at the top. It did not.
- **Fix:** in that card add: "28-gene rank rho 0.73; in GSE118014 itself CHGA ranks first and CDH17 drops to 8th (38.1, 48.5% positive), so the top target is cohort-sensitive."

### P1-3. SSTR2 is HIGH_OFF_TUMOR_RISK in step 01 and promoted as a vaccine antigen in step 04
- **Measured:** SSTR2 `max_tier1 = 5.11` (Brain_Cerebellum), risk flag `HIGH_OFF_TUMOR_RISK`, PanNET TWS 34.4. Step 04 lists SSTR2 peptides as the dendritic-cell arm without saying why the risk flag does not block a vaccine.
- **Fix:** add one sentence to the step 04 lede: "Step 01 scores CAR-NK on-target killing of normal cells. A peptide vaccine acts through HLA presentation and T-cell priming, so SSTR2 remains a vaccine candidate despite high cerebellar RNA and calls for an autoimmune safety review."

### P1-4. GroupKFold by central 5-mer does not block 1-residue shifted duplicates
- **Measured:** folds are grouped on `seq[2:7]`. A 9-mer shifted by one residue shares 8 of 9 positions but gets a different central 5-mer, so it can land in another fold.
- **Fix:** add one sensitivity run grouping by 7-mer `seq[1:7]` (or by CD-HIT 80% clusters) and report the resulting AUROC beside 0.7035. If it holds within 0.01 to 0.02, the critique is pre-empted; the group report states why.

### P1-5. Scorer plain-text shows the weak selected allele without naming the best allele
- **Measured:** for `GRSSCTINW` with `HLA-A*02:01`, the page says "With HLA-A*02:01 it binds at an IC50 of 28233.0 nM" and shows EpiRank 73.1. The score comes from the best allele, HLA-B*27:05 at 116.9 nM. `web/app.js` `plainScorerText` prints `affinity_nm_selected_allele` only, even though the API returns `precomputed_best_allele`, `best_affinity_nm` and `best_presentation_percentile`.
- **Fix:** in `plainScorerText`, when `j.precomputed_best_allele` exists and differs from `j.allele`, append: "best allele HLA-B*27:05 at 116.9 nM drives the presentation term."

---

## 6. P2 polish findings

1. **Stale gate count in the page.** `web/index.html` "Take it with you" card says `(62 static gates, 66 with the live app)`. The gate suite is now **124 static and 128 live** (README badge is correct). Update the sentence.
2. **No social share card.** 0 `property="og:` and 0 `twitter:` tags in `<head>`. A LinkedIn or Teams share shows the bare title. Add `og:title`, `og:description`, `og:image` (use `preview.png`), `og:url`, `og:type=website`, `twitter:card=summary_large_image`.
3. **Footer `/api/docs` link breaks on the static mirror.** The relative href resolves to `https://drgm87.github.io/api/docs` (404). Point it at the Modal host with an absolute URL or label it "Modal deployment only".
4. **Mobile 390 px overflow.** Measured `document.documentElement.scrollWidth = 544` against `clientWidth = 390` (+154 px). `.topbar-inner` does not wrap at 760 px (`#pathNav` right edge 456, `.top-actions` right edge 544, clipped by `body { overflow-x: hidden }`); the vaccine `.seg` filter ends at 407 px. Fix: inside `@media (max-width: 760px)` add `.topbar-inner { flex-wrap: wrap; height: auto; padding: 8px 0; } .path { width: 100%; overflow-x: auto; justify-content: flex-start; } .seg { flex-wrap: wrap; }`.
5. **Mouse quadrant label overlap.** In `preview_mouse.png` the "xenograft only" annotation sits on the y=5 dashed line next to the CDH17 label. Move it to y=4.6 or to the left.
6. **Narrow side card in 04 Vaccine.** The "79 / 94" residue summary wraps awkwardly in its column. Shorten to "79/94 ext. identical" or widen the column by 12 px.
7. **Missing LICENSE file.** README says "MIT-style research use" but there is no `LICENSE` at the repo root. Add it.
8. **HTML comments out of step.** Comments still read `STEP 03 VACCINE` and `STEP 04 MODEL` while the visible numbers are 04 and 05. Cosmetic only.
9. **First-load weight.** 2.16 MB gzip, with Plotly at 1.3 MB. Fine on desktop; if mobile speed matters later, defer Plotly or move to a partial bundle.

---

## 7. What this audit confirms is genuinely strong

| Strength | Evidence |
| :--- | :--- |
| Reproducible, real numbers | 124 static and 128 live assertions pass against the JSON artifacts; all 17 headline figures re-derived independently |
| Built-in controls that most prototypes skip | label-shuffle control 0.5068 (chance), bootstrap CI 0.6976 to 0.7091, 20,000 Dirichlet weight draws, leave-one-out, calibration ECE 0.0744 |
| Honest data corrections | GSE98894 subtype counts corrected to 113 / 81 / 18; GSE73339 correctly treated as human (29 samples) rather than mouse; GTEx column count corrected to 68; MICA / MICB / HLA-E flagged as unquantified in GSE98894 |
| Real biological find in SSTR2 | whole ectodomain 84.0% identical human vs mouse, ECL1 and ECL2 **100.0%** identical, ECD1 N-terminus 67.4% (independent from UniProt P30874 vs P30875) |
| Disclaimers placed where they cannot be missed | hero flag, band under hero, chapter 07 status card, scorer note, footer |
| Blind-safe authorship and git history | author pill `A. Z. Abdelaal, MBBCh, PGD \| github.com/DrGM87`; every commit authored as `DrGM87` |
| Offline behavior | `bundle.js` fallback renders 33 plots and 2 WebGL scenes from `file://`; scorer falls back client-side when the API is absent |
| Visual quality | screenshot pass: clean hierarchy, legible charts, consistent palette, no broken plots in the five captures reviewed |

---

## 8. Blind-screening and dIscOverNET handoff checklist

- **Links allowed in CV, forms and emails:**
  - `https://drgm87.github.io/net-immunoatlas/`
  - `https://github.com/DrGM87/net-immunoatlas`
- **Links NOT allowed until fixed:** `https://<workspace>--net-immunoatlas-web.modal.run` (first name in the URL).
- **One bullet for the blind CVs (`03_CV_Abdelaal_DC3`, `DC4`, `DC6`):**
  `- Built NET-ImmunoAtlas (github.com/DrGM87/net-immunoatlas), an open in-silico atlas of 28 NET surface targets across 212 GEP-NET transcriptomes, GTEx vital-organ safety baselines, murine RIP1-Tag2 conservation, and 16,134 MHC-I peptides scored with MHCflurry 2.1.2 and an ESM-2 T-cell head (out-of-fold AUROC 0.7035).`
- **DC4 form upgrade:** change Question `6. C)` (computational antigen and epitope prediction) from `Basic` to `Good`, and cite the SSTR2 peptide ranker with the clause "in silico prediction, not a bench assay".
- **Numbers safe to quote verbatim:** 212 (113 / 81 / 18), 33, 28 genes, 16,134 peptides (1,862 shipped), 0.7035 out-of-fold AUROC, 100% ECL1 and ECL2 identity, Spearman 0.73 across 28 genes (with the P1-2 caveat added first).
- **Before sending:** apply P0-1, P0-2, P1-1 and P1-2; rerun `python verify_build.py`; check for 0 first-name hits again.

---

## 9. Verdict

The built platform exceeds the blueprint in every scientific direction that matters (NK synapse chapter, AlphaFold plus 7XNA superposition, population coverage, proteome uniqueness, live scorer, control experiments, 3D scenes). It is ready to cite on the dIscOverNET applications **after the four fixes in section 8**, and the single hard rule is simple: **link the GitHub Pages mirror, never the raw Modal URL while the workspace carries the first name.**

---

## 10. Fix log (2026-12-21, after this audit)

| Finding | Status | What changed |
| :--- | :---: | :--- |
| P0-1 Modal workspace slug in URL | mitigated (Fix A) | No concrete modal.run URL is present in any tracked file, the site or the README; the footer link to /api/docs was replaced with a link to modal_serve.py on GitHub; a new blind-CV gate fails if a concrete modal.run URL is ever committed. Fix B (renaming the workspace) has no Modal CLI command (`modal workspace` exposes only members, proxy-tokens and settings for image-builder-version and default-environment); rename it in the Modal dashboard if a Modal-hosted link is wanted. Cite only the Pages mirror and the GitHub repo. |
| P0-2 logs/ carries first name | fixed | `logs/` deleted; already gitignored. |
| P1-1 CDH17 gut caveat | fixed | Conclusion card retitled with the caveat; safety insight row adds a GI caveat card; scorecard has a new "Gut max" column (ileum, colon, stomach) with a GI risk badge above 5.0 log2; answerSafety and README state colon 7.17 / ileum 6.89 for CDH17 and colon 7.91 / ileum 5.13 for CEACAM5. |
| P1-2 replication hides CDH17 rank 8 in GSE118014 | fixed | Insight card, answerSafety, conclusion card and README now say CHGA ranks first and CDH17 falls to 8th (38.1, 48.5% positive) in GSE118014. |
| P1-3 SSTR2 high-risk CAR flag vs vaccine use | fixed | Step 04 lede adds the CAR-NK killing vs HLA presentation distinction and the autoimmune safety review sentence (max tier-1 5.11 log2, cerebellum). |
| P1-4 GroupKFold shifted duplicates | fixed | New `modal_sensitivity.py` (L4, 5.0 min) reuses the same data, embeddings and heads: 5-mer grouping reproduces 0.7035 exactly; 7-mer grouping gives 0.7093 (delta +0.0058; LightGBM 0.6931, MLP 0.6924). New validation card + `analysis_sensitivity.json` + README row + Limitations bullet. |
| P1-5 scorer plain text hides best allele | fixed | `plainScorerText` now adds "the score is driven by the best allele HLA-B*27:05 at 116.9 nM" when it differs from the selected allele. Verified with GRSSCTINW / HLA-A*02:01. |
| P2-1 stale gate count | fixed | Page now says 133 static gates, 137 with the live app (same as verify_build.py and the README). |
| P2-2 no social share card | fixed | og:title, og:description, og:image (Pages mirror preview.png), og:url, og:type and twitter:card summary_large_image added to head. |
| P2-3 /api/docs link broken on mirror | fixed | Footer link now points at github.com/DrGM87/net-immunoatlas/blob/main/modal_serve.py. |
| P2-4 390 px overflow | fixed | Top bar wraps, path bar scrolls horizontally, segs wrap, footer grid collapses to one column, insight rows single column. Measured scrollWidth == clientWidth at 390, 360 and 768 px. |
| P2-5 quadrant label overlap | fixed | "xenograft only" annotation moved to the lower-left area (x 0.015, y 0.12 paper coordinates). |
| P2-6 narrow residue card | fixed | Summary shortened to "79/94" with "ext. residues identical in mouse; ECL1 and ECL2 complete". |
| P2-7 missing LICENSE | fixed | MIT LICENSE added (code and generated artifacts); data remain under source terms; README updated. |
| P2-8 stale HTML comments | fixed | STEP 04 VACCINE, STEP 05 MODEL, STEP 06 METHODS, STEP 07 CONCLUSION. |
| P2-9 first-load weight | open (accepted) | Plotly remains 1.3 MB gzip; deferred unless mobile-first speed becomes a requirement. |

Re-run after fixes: `python verify_build.py` gives 133/133 PASS; `python verify_build.py --url <deployed app>` gives 137/137 PASS; mobile 390 / 360 / 768 px overflow 0 px; 34 Plotly plots; no concrete modal.run URL in tracked files.
