/* NET-ImmunoAtlas front-end v2: guided four-step path with interactive charts.
   Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87 */
(function () {
  'use strict';

  // ------------------------------------------------------------------ tokens
  var C = {
    ink: '#14161A', ink2: '#3B4150', muted: '#6C7280', faint: '#8C929C',
    grid: 'rgba(20,22,26,0.07)', axis: 'rgba(20,22,26,0.22)',
    blue: '#2E5BFF', blueInk: '#1F3FD6', teal: '#0F9D8C', tealInk: '#0B6E63',
    amber: '#E19000', amberInk: '#8A5A00', red: '#DC3B2E', redInk: '#A32A20',
    violet: '#6D4AFF', violetInk: '#4B2ECC', slate: '#64748B', sky: '#0EA5E9', pink: '#D6409F', lime: '#65A30D'
  };
  var TIER_COLOR = { CLEAN_VITAL_WINDOW: C.teal, MODERATE_CAUTION: C.amber, HIGH_OFF_TUMOR_RISK: C.red, UNKNOWN: '#94A3B8' };
  var TIER_LABEL = { CLEAN_VITAL_WINDOW: 'Clean vital window', MODERATE_CAUTION: 'Moderate caution', HIGH_OFF_TUMOR_RISK: 'High off-tumour risk', UNKNOWN: 'Not scored' };
  var TIER_SHORT = { CLEAN_VITAL_WINDOW: 'Clean window', MODERATE_CAUTION: 'Moderate caution', HIGH_OFF_TUMOR_RISK: 'High off-tumour risk', UNKNOWN: 'Not scored' };
  var TIER_BADGE = { CLEAN_VITAL_WINDOW: 'badge-clean', MODERATE_CAUTION: 'badge-caution', HIGH_OFF_TUMOR_RISK: 'badge-risk', UNKNOWN: 'badge-tmintra' };
  var ROLE_LABEL = { CAR_Target: 'CAR-NK target', NK_Ligand: 'NK-cell ligand', NK_Checkpoint: 'NK checkpoint', TIME_Suppressor: 'TIME suppressor', Cytokine_Armoring: 'Cytokine armoring', NET_Marker: 'NET marker' };
  var ROLE_COLOR = { CAR_Target: C.blue, NK_Ligand: C.teal, NK_Checkpoint: C.violet, TIME_Suppressor: C.red, Cytokine_Armoring: C.amber, NET_Marker: C.slate };
  var TISSUE_SHORT = {
    Heart_Left_Ventricle: 'Heart LV', Heart_Atrial_Appendage: 'Heart AA', Lung: 'Lung', Liver: 'Liver',
    Kidney_Cortex: 'Kidney ctx', Brain_Cortex: 'Brain ctx', Brain_Cerebellum: 'Cerebellum',
    Whole_Blood: 'Whole blood', Artery_Aorta: 'Aorta', Pancreas: 'Pancreas',
    Small_Intestine_Terminal_Ileum: 'Ileum', Colon_Transverse: 'Colon', Stomach: 'Stomach',
    Pituitary: 'Pituitary', Adrenal_Gland: 'Adrenal', Skin_Sun_Exposed_Lower_leg: 'Skin'
  };
  var HEAT_SHORT = {
    Heart_Left_Ventricle: 'Heart LV', Heart_Atrial_Appendage: 'Heart AA', Lung: 'Lung', Liver: 'Liver',
    Kidney_Cortex: 'Kidney', Brain_Cortex: 'Brain', Brain_Cerebellum: 'Cerebel', Whole_Blood: 'Blood', Artery_Aorta: 'Aorta',
    Pancreas: 'Pancr', Small_Intestine_Terminal_Ileum: 'Ileum', Colon_Transverse: 'Colon', Stomach: 'Stomach',
    Pituitary: 'Pituit', Adrenal_Gland: 'Adrenal', Skin_Sun_Exposed_Lower_leg: 'Skin'
  };
  var COHORT_LABEL = { PanNET: 'PanNET', siNET: 'siNET', rNET: 'rNET', GSE118014: 'GSE118014' };
  var STAGES = ['Normal Islet', 'Hyperplastic Islet', 'Angiogenic Islet', 'Insulinoma Tumor', 'Met-Like Primary / Liver Met'];
  var STAGE_TICK = ['Normal islet<br>n=3', 'Hyperplastic<br>n=3', 'Angiogenic<br>n=3', 'Insulinoma<br>n=5', 'Met-like / liver<br>n=8'];
  var STAGE_SHORT = ['Normal islet', 'Hyperplastic', 'Angiogenic', 'Insulinoma', 'Met-like / liver met'];
  var VERDICT_COLOR = {
    'Cross-Reactive scFv Candidate': C.teal, 'Requires Murine Surrogate scFv': C.amber,
    'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)': C.violet, 'Reference (not a CAR target)': '#94A3B8'
  };
  var VERDICT_SHORT = {
    'Cross-Reactive scFv Candidate': 'Cross-reactive', 'Requires Murine Surrogate scFv': 'Mouse surrogate needed',
    'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)': 'Xenograft only', 'Reference (not a CAR target)': 'Reference gene'
  };
  var GENE_COLOR = { SEZ6: C.blue, CDH17: C.teal, DLL3: C.amber, INSM1: C.red, CHGA: C.violet, SSTR2: C.sky, SYP: C.slate };
  var TRAJ_COLORS = [C.blue, C.teal, C.amber, C.red, C.violet, C.sky, C.pink, C.slate, C.lime, '#B45309'];
  var PEPTIDE_DOMAIN = {
    Strict_Extracellular: ['badge-strict', 'Strict extracellular'],
    Juxtamembrane_Extended_ECD: ['badge-juxta', 'Juxtamembrane +/-5'],
    Transmembrane_Intracellular: ['badge-tmintra', 'TM / intracellular']
  };
  var KD = { I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7, S: -0.8, W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5, N: -3.5, K: -3.9, R: -4.5 };
  var AA20 = 'ACDEFGHIKLMNPQRSTVWY';
  var PLOT_CONFIG = { displayModeBar: false, responsive: true, scrollZoom: false };
  var BOX_PLOT_CONFIG = { displayModeBar: false, responsive: true };

  var state = { cohort: 'PanNET', trajOn: {}, window3d: false, proteinMode: 'hotspot', proteinSpin: true, scoreBusy: false, nkMode: 'rho', pepDom: 'all', pepLen: 'all', pepAllele: 'any', scoreSort: { key: 'tws', dir: -1 } };
  var D = null;   // { sur, bri, epi }
  var R = null;   // residue lookup
  var inst = { hero: null, protein: null, windowScene: null };
  var PRE = null; // precomputed peptide lookup

  // ------------------------------------------------------------------ helpers
  function $(sel, root) { return (root || document).querySelector(sel); }
  function $$(sel, root) { return Array.prototype.slice.call((root || document).querySelectorAll(sel)); }
  function esc(s) {
    return String(s === null || s === undefined ? '' : s).replace(/[&<>"']/g, function (m) {
      return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[m];
    });
  }
  function num(x) { return (x === null || x === undefined || x === '' || isNaN(Number(x))) ? null : Number(x); }
  function fmt(x, d) { var v = num(x); return v === null ? 'n/a' : v.toFixed(d === undefined ? 1 : d); }
  function fmtInt(x) { var v = num(x); return v === null ? 'n/a' : Math.round(v).toLocaleString('en-US'); }
  function pctTxt(x, d) { var v = num(x); return v === null ? 'n/a' : v.toFixed(d === undefined ? 0 : d) + '%'; }
  function clamp(x, a, b) { return Math.max(a, Math.min(b, x)); }
  function toast(msg) {
    var t = $('#toast'); if (!t) return;
    t.textContent = msg; t.classList.add('on');
    clearTimeout(toast._t); toast._t = setTimeout(function () { t.classList.remove('on'); }, 2600);
  }
  function axis(extra) {
    return Object.assign({
      gridcolor: C.grid, zerolinecolor: 'rgba(20,22,26,0.2)', linecolor: C.axis,
      ticks: 'outside', ticklen: 4, tickcolor: C.axis,
      tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.muted },
      automargin: true, showline: true
    }, extra || {});
  }
  function baseLayout(extra) {
    var base = {
      font: { family: 'DM Sans, system-ui, -apple-system, Segoe UI, sans-serif', size: 12, color: C.ink2 },
      paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
      margin: { l: 56, r: 16, t: 12, b: 46 },
      hoverlabel: { bgcolor: '#14161A', bordercolor: '#14161A', font: { family: 'DM Sans, sans-serif', size: 12, color: '#fff' } },
      hovermode: 'closest', showlegend: false, dragmode: false
    };
    return Object.assign(base, extra || {});
  }
  function plot(el, traces, layout, config) {
    if (!el || !window.Plotly) return;
    window.Plotly.react(el, traces, layout, config || PLOT_CONFIG);
  }

  // ------------------------------------------------------------------ glossary and plain words
  var GLOSSARY = [
    { key: 'gep-net', term: 'GEP-NET', text: 'Gastro-enteropancreatic neuroendocrine tumour. A cancer of hormone-making neuroendocrine cells in the pancreas, small intestine, rectum or stomach. Usually slow-growing, sometimes spread to the liver.' },
    { key: 'pannet', term: 'PanNET', text: 'Pancreatic neuroendocrine tumour, the pancreatic subtype of GEP-NET. 113 samples in GSE98894 plus 33 in GSE118014 are used here.' },
    { key: 'sstr2', term: 'SSTR2', text: 'Somatostatin receptor type 2. A seven-transmembrane receptor on neuroendocrine cells, already the target of somatostatin analogues and DOTATATE imaging, and the vaccine target of step 04.' },
    { key: 'surface-antigen', term: 'Surface protein (antigen)', text: 'A protein exposed on the outside of the cell membrane, where an antibody, a CAR-NK receptor or another immune receptor can reach it. Only a minority of proteins are reachable.' },
    { key: 'car-nk', term: 'CAR-NK cell', text: 'A natural killer cell engineered to carry a chimeric antigen receptor: an extracellular recognition domain (usually an scFv) fused to signalling domains. It kills any cell that displays its target.' },
    { key: 'nk-cell', term: 'NK cell (natural killer cell)', text: 'An innate lymphocyte that kills infected and tumour cells without prior sensitisation. CAR-NK therapy gives it a chimeric antigen receptor against a chosen surface protein; its own receptors (NKG2D, DNAM-1) also read stress ligands such as MICA, MICB, ULBP1, PVR and NECTIN2.' },
    { key: 'armoring', term: 'IL-15 armoring', text: 'Engineering NK cells to carry IL-15, which keeps them alive and active after infusion. IL15 is one of the 28 panel genes because a CAR-NK product can be armed with it.' },
    { key: 'scfv', term: 'scFv', text: 'Single-chain variable fragment: the antigen-binding tip of an antibody, used as the targeting sensor of a CAR-NK cell or a bispecific. It recognises a small surface patch, roughly 5 to 15 amino acids.' },
    { key: 'on-target', term: 'On-target, off-tumour toxicity', text: 'Damage to healthy tissue caused by a therapy hitting its intended target where that target is also present. The central safety risk for CAR-NK cells.' },
    { key: 'ectodomain', term: 'Ectodomain', text: 'The part of a membrane protein outside the cell. Antibodies and CAR-NK receptors can only touch the ectodomain.' },
    { key: 'ecl', term: 'ECL (extracellular loop)', text: 'Loops connecting transmembrane helices facing the outside. In SSTR2, ECL1 (residues 104 to 118) and ECL2 (182 to 207) are 100% identical between human and mouse.' },
    { key: 'tm', term: 'Transmembrane helix', text: 'About 20 hydrophobic amino acids that cross the cell membrane. SSTR2 has seven; the membrane interior is invisible to antibodies.' },
    { key: 'juxtamembrane', term: 'Juxtamembrane region', text: 'The five amino acids on either side of a membrane boundary. Peptides here can still be presented.' },
    { key: 'tws', term: 'Therapeutic Window Score (TWS)', text: 'A 0 to 100 score built for this atlas: 0.60 x window + 0.30 x fraction of tumours positive + 0.10 x has an ectodomain. The window is the tumour median minus a penalty for the highest and average expression in nine vital organs.' },
    { key: 'gtex', term: 'GTEx', text: 'Genotype-Tissue Expression project: public RNA expression across normal human tissues. Version 10 gives median TPM for 68 tissues, used here as the normal-organ baseline.' },
    { key: 'log2', term: 'log2(TPM+1) and log2(CPM+1)', text: 'Log-transformed expression. TPM and CPM correct for sequencing depth; adding 1 avoids the log of zero; each unit is a doubling of RNA level.' },
    { key: 'tier1', term: 'Tier-1 vital organs', text: 'The nine normal tissues where on-target damage is dose-limiting or fatal: heart (left ventricle, atrial appendage), lung, liver, kidney cortex, brain cortex, cerebellum, whole blood and aorta.' },
    { key: 'rip1-tag2', term: 'RIP1-Tag2 (RT2) mouse', text: 'A transgenic mouse expressing the SV40 T antigen in pancreatic islet cells. It develops islet tumours in stages: normal islet, hyperplastic, angiogenic, insulinoma, then liver metastases.' },
    { key: 'angiogenic', term: 'Angiogenic switch', text: 'The stage when a small tumour starts recruiting new blood vessels to grow beyond a few millimetres. Stage 3 of the RIP1-Tag2 model.' },
    { key: 'identity', term: 'Sequence identity', text: 'The percentage of positions where two aligned protein sequences carry the same amino acid. Whole-ectodomain identity hides local differences: the SSTR2 loops ECL1 and ECL2 are 100% identical although the whole ectodomain is 84%.' },
    { key: 'ortholog', term: 'Ortholog', text: 'The same gene in another species, inherited from a common ancestor. SSTR2 (human P30874) and Sstr2 (mouse P30875) are orthologs.' },
    { key: 'hla', term: 'HLA (human leukocyte antigen)', text: 'The human MHC proteins that present peptides on the cell surface. A patient carries six class-I HLA alleles; this atlas uses 12 common HLA supertypes to estimate coverage.' },
    { key: 'mhc-class-i', term: 'MHC class I', text: 'The molecule that shows 8 to 11 amino acid peptides derived from proteins inside the cell to CD8 T cells. A peptide must bind MHC class I, survive processing and reach the surface.' },
    { key: 'peptide', term: 'Peptide (epitope)', text: 'The short amino acid sequence actually shown to a T cell. This atlas tests every 8, 9, 10 and 11 residue window from seven NET antigens.' },
    { key: 'tcr', term: 'TCR (T-cell receptor)', text: 'The receptor on a T cell that recognises a peptide sitting in an HLA molecule. It reads the central residues P4 to P(L-1) while the ends are anchored in the groove.' },
    { key: 'epitope', term: 'Epitope', text: 'The exact part of an antigen recognised by a T cell or antibody. For CD8 T cells it is the presented peptide; for a CAR-NK cell it is the surface patch bound by the scFv.' },
    { key: 'ic50', term: 'IC50 (binding affinity, nM)', text: 'The peptide concentration giving half-maximal binding to an HLA molecule. Lower is tighter: under 50 nM strong, 50 to 500 nM weak or moderate, above 500 nM unlikely to be presented.' },
    { key: 'processing', term: 'Processing score', text: 'MHCflurry prediction of how well the peptide survives proteasomal cleavage and transport into the cell. A peptide that binds but is never processed does not reach the surface.' },
    { key: 'presentation', term: 'Presentation percentile', text: 'How the combined binding and processing score ranks against a reference peptide set. Lower is better: top 0.5% is elite, and 2% is the cap used in the presentation term.' },
    { key: 'promiscuity', term: 'HLA promiscuity', text: 'The fraction of the 12 HLA supertypes that bind the peptide under 500 nM. A promiscuous peptide could cover patients with many HLA types.' },
    { key: 'esm2', term: 'ESM-2', text: 'A protein language model pretrained on hundreds of millions of sequences to predict masked amino acids. Its internal embeddings capture sequence patterns that correlate with structure and immune recognition; 650M is the size used here.' },
    { key: 'mhcflurry', term: 'MHCflurry 2.1.2', text: 'An open-source MHC class-I prediction tool. It predicts binding affinity (IC50), antigen processing and a combined presentation percentile for any peptide and HLA allele.' },
    { key: 'iedb', term: 'IEDB', text: 'Immune Epitope Database (NIH). 126,289 human class-I T-cell assays were downloaded; 30,934 unique peptides had a consistent positive or negative label.' },
    { key: 'groupkfold', term: 'GroupKFold by central 5-mer', text: 'A cross-validation split that keeps peptides sharing the same central five amino acids in one fold, so near-identical variants cannot inflate the score.' },
    { key: 'auroc', term: 'AUROC', text: 'Area under the receiver operating characteristic curve: the probability that the model ranks a true positive above a true negative. 0.5 is chance, 1.0 is perfect; 0.70 is useful triage.' },
    { key: 'auprc', term: 'AUPRC', text: 'Area under the precision-recall curve. With a positive rate of 38%, chance precision is 0.38; 0.61 means the top-ranked peptides are enriched for real hits.' },
    { key: 'calibration', term: 'Calibration', text: 'Whether predicted probabilities match observed frequencies. A point on the diagonal means that when the model says 0.7, about 70% of such peptides were truly positive.' },
    { key: 'epirank', term: 'NET-EpiRank', text: 'This atlas priority score, 0 to 100: 45% presentation + 35% ESM-2 T-cell probability + 20% HLA promiscuity. High means likely presented, likely immunogenic and likely to cover many HLA types.' },
    { key: 'ptcr', term: 'ESM-2 pTCR', text: 'Probability (0 to 1) from the peptide-immunogenicity model that the peptide would trigger a human T-cell response, given its sequence alone. Not an HLA-specific binding score.' },
    { key: 'bulge', term: 'TCR-facing bulge (P4 to P(L-1))', text: 'The central residues that stick out of the HLA groove and are touched by the T-cell receptor. The model keeps a separate mean embedding of them.' },
    { key: 'sankey', term: 'Sankey diagram', text: 'A flow diagram in which the width of each ribbon is proportional to a quantity moving from one stage to the next. Used here to show how samples and peptides flow from data sources into results.' },
    { key: 'correlation', term: 'Correlation (r)', text: 'A number between -1 and +1 describing how two variables move together. Here it is Pearson r between score components: near +1 means the two ingredients carry the same information.' },
    { key: 'bootstrap', term: 'Bootstrap confidence interval', text: 'Resample the measured items with replacement many times (2,000 here) and recompute the statistic; the middle 95% of those recomputations is the interval. It shows how much the headline number could move with a different sample of peptides.' },
    { key: 'anchor', term: 'Anchor residue (P2 and P9)', text: 'The residues at the second and last position that slot into pockets of the HLA molecule. Different HLA types prefer different anchors; the fallback scorer uses training-data anchor frequencies.' },
    { key: 'hpa', term: 'Human Protein Atlas (HPA)', text: 'A public database of RNA and antibody-based protein localisation across human tissues and cells. Its protein tissue specificity, distribution and expression cluster are used here as an orthogonal check on the RNA-based safety call.' },
    { key: 'population-coverage', term: 'Population coverage', text: 'The share of people in a population expected to recognise at least one peptide of a set, given the HLA alleles each peptide is predicted to bind and the allele frequencies of that population. Computed with the IEDB Population Coverage 3.0.2 algorithm on AFND genotype frequencies.' },
    { key: 'afnd', term: 'AFND', text: 'Allele Frequency Net Database: collated HLA allele frequencies by population. The IEDB population coverage tool ships a genotype frequency table derived from it; that table is what this atlas uses.' },
    { key: 'proteome', term: 'Human proteome uniqueness', text: 'Whether the core of a peptide appears in any other human protein. Each peptide central 9-mer is searched against all 20,429 reviewed human proteins (UniProt Swiss-Prot), excluding the peptide own gene; zero other carriers means a sequence-unique epitope.' },
    { key: 'sasa', term: 'Relative solvent accessibility (RSA)', text: 'How exposed a residue is on the protein surface, 0 (buried) to 1 (fully exposed), computed with Shrake-Rupley on the AlphaFold SSTR2 model normalised by the maximum accessibility of each amino acid. Exposed extracellular residues are the ones an antibody or scFv can touch.' },
    { key: 'pdb', term: 'Experimental structure (7XNA)', text: 'A cryo-EM structure of SSTR2 from the Protein Data Bank. Its C-alpha atoms were superposed onto the AlphaFold model with a Kabsch alignment: 293 shared residues, C-alpha RMSD 3.4 A.' }
  ];

  function openGlossary(key) {
    var items = GLOSSARY.map(function (g) {
      return '<div class="gl-term' + (g.key === key ? ' is-target' : '') + '" id="gl-' + g.key + '">' +
        '<div class="gl-term-name">' + esc(g.term) + '</div><p>' + esc(g.text) + '</p></div>';
    }).join('');
    openDrawer('Glossary<span class="sub">' + GLOSSARY.length + ' plain-language definitions. Click any dashed term in a chart note to jump here.</span>',
      '<div class="gl-note">Biology, statistics and data sources in one place. Nothing here is assumed knowledge.</div>' + items);
    var el = key ? document.getElementById('gl-' + key) : null;
    if (el) setTimeout(function () { el.scrollIntoView({ block: 'center', behavior: 'smooth' }); }, 160);
  }

  function plainGeneText(g, cohort, flag) {
    var t = g.tumor[cohort] || {};
    var vital = g.gtex.max_tier1_tissue ? (TISSUE_SHORT[g.gtex.max_tier1_tissue] || g.gtex.max_tier1_tissue) : 'vital organs';
    var s = g.symbol + ' (' + (ROLE_LABEL[g.role] || g.role) + '). Across ' + (t.n_cohort || t.n || 'the') + ' ' + (COHORT_LABEL[cohort] || cohort) + ' samples, ' + pctTxt(t.pct_positive) + ' express it and the median level is ' + fmt(t.median, 2) + ' (log2 scale; higher means more RNA). ';
    if (flag === 'CLEAN_VITAL_WINDOW') s += 'No vital organ reads above 2.5, so a binder should mostly meet tumour cells.';
    else if (flag === 'MODERATE_CAUTION') s += 'The highest vital-organ read is ' + fmt(g.gtex.max_tier1, 2) + ' in ' + vital + ', so some normal cells carry the target and safety needs care.';
    else s += 'The highest vital-organ read is ' + fmt(g.gtex.max_tier1, 2) + ' in ' + vital + ': on-target damage there is the main safety worry.';
    return s;
  }
  function plainBridgeText(g) {
    var id = g.ectodomain_identity_pct;
    var s = g.symbol + ' and mouse ' + g.mouse_symbol + ' share ' + (id === null ? 'an unmeasurable fraction of' : fmt(id, 1) + '% identical') + ' letters across the part of the protein outside the cell. ';
    if (g.verdict === 'Cross-Reactive scFv Candidate') s += 'The mouse gene is also expressed in RIP1-Tag2 tumours, so one binder should recognise both species.';
    else if (g.verdict === 'Requires Murine Surrogate scFv') s += 'The mouse gene is expressed in RIP1-Tag2 tumours, but the outside differs enough that a mouse-specific binder is needed.';
    else if (g.verdict === 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)') s += 'Mouse RIP1-Tag2 tumours read little or none of it, so testing is limited to human tumours grown in immune-deficient mice.';
    else s += 'It is a reference gene, not a CAR-NK target.';
    s += ' In RIP1-Tag2 the insulinoma median is ' + fmt((g.stage_median || {})['Insulinoma Tumor'], 2) + ', against ' + fmt((g.stage_median || {})['Normal Islet'], 2) + ' in normal islets.';
    return s;
  }
  function plainPeptideText(p) {
    var domTxt = p.domain === 'Strict_Extracellular' ? 'strictly extracellular' : (p.domain === 'Juxtamembrane_Extended_ECD' ? 'at the membrane edge' : 'transmembrane or intracellular');
    var cls = p.best_affinity_nm < 50 ? 'a strong binder' : (p.best_affinity_nm < 500 ? 'a weak to moderate binder' : 'unlikely to bind well');
    return p.peptide + ' is a ' + p.length + '-amino-acid window from ' + p.gene + ' (' + domTxt + ', residues ' + p.start + ' to ' + p.end + '). It is predicted to bind ' + p.best_allele + ' at an IC50 of ' + fmt(p.best_affinity_nm, 1) + ' nM (' + cls + '), and the ESM-2 model rates its T-cell look at ' + fmt(p.p_tcr, 2) + ' out of 1. Combined NET-EpiRank: ' + fmt(p.epirank, 1) + ' out of 100.';
  }
  function plainResidueText(r) {
    return 'Residue ' + r.pos + ' (' + r.aa + ') sits in the ' + String(r.topology).toLowerCase() + ' part of SSTR2 and is ' + (r.conserved_mouse ? 'identical' : 'different') + ' in mouse. The best peptide covering it reaches a NET-EpiRank of ' + fmt(r.max_epirank, 1) + ' (T-cell probability ' + fmt(r.max_p_tcr, 3) + '), with ' + r.n_peptides + ' peptides spanning this position.';
  }
  function plainScorerText(j, rec) {
    var head = 'This peptide scores ' + fmt(j.epirank_score, 1) + ' out of 100.';
    var tail = [];
    if (j.affinity_nm_selected_allele !== undefined && j.affinity_nm_selected_allele !== null) tail.push('With ' + j.allele + ' it binds at an IC50 of ' + fmt(j.affinity_nm_selected_allele, 1) + ' nM');
    var bestAl = j.precomputed_best_allele || j.best_allele || (rec && rec.best_allele) || null;
    var bestAff = num(j.best_affinity_nm) !== null ? j.best_affinity_nm : (rec ? rec.best_affinity_nm : null);
    if (bestAl && bestAl !== j.allele && num(bestAff) !== null) tail.push('the score is driven by the best allele ' + bestAl + ' at ' + fmt(bestAff, 1) + ' nM');
    else if (j.best_affinity_nm !== undefined && j.best_affinity_nm !== null) tail.push('Its best HLA is ' + (j.precomputed_best_allele || (rec && rec.best_allele) || 'n/a') + ' at ' + fmt(j.best_affinity_nm, 1) + ' nM');
    tail.push('the ESM-2 model gives it a ' + fmt(j.tcr_immunogenicity_prob, 2) + ' probability of looking T-cell-foreign');
    if (j.mouse_identity_pct !== undefined && j.mouse_identity_pct !== null) tail.push('the same window is ' + fmt(j.mouse_identity_pct, 0) + '% identical in mouse');
    return head + ' ' + tail.join('; ') + '.' + (j.method === 'precomputed_mhcflurry_esm2' ? '' : ' (Simplified fallback model: treat as a rough guide.)');
  }

  // ------------------------------------------------------------------ drawer
  function openDrawer(titleHtml, bodyHtml) {
    $('#drawerTitle').innerHTML = titleHtml;
    $('#drawerBody').innerHTML = bodyHtml;
    $('#drawerBody').scrollTop = 0;
    $('#drawer').classList.add('is-open');
    $('#drawer').setAttribute('aria-hidden', 'false');
    $('#backdrop').classList.add('on');
  }
  function closeDrawer() {
    $('#drawer').classList.remove('is-open');
    $('#drawer').setAttribute('aria-hidden', 'true');
    $('#backdrop').classList.remove('on');
  }
  function barRow(label, frac, valueText, cls) {
    return '<div class="bar-row"><span class="bl">' + esc(label) + '</span><span class="bar-track"><span class="bar-fill ' + (cls || '') + '" style="width:' + clamp(frac * 100, 0, 100).toFixed(1) + '%"></span></span><span class="bv">' + esc(valueText) + '</span></div>';
  }

  // ------------------------------------------------------------------ gene / bridge / peptide / residue drawers
  function geneBySymbol(sym) { return D.sur.genes.filter(function (g) { return g.symbol === sym; })[0]; }
  function bridgeBySymbol(sym) { return D.bri.genes.filter(function (g) { return g.symbol === sym; })[0]; }

  function openGeneDrawer(sym) {
    var g = geneBySymbol(sym); if (!g) return;
    var cohort = state.cohort;
    var tw = g.tws[cohort] || {};
    var flag = tw.risk_flag || g.risk_flag || 'UNKNOWN';
    var plain = plainGeneText(g, cohort, flag);
    var cohorts = ['PanNET', 'siNET', 'rNET', 'GSE118014'];
    var twsBars = cohorts.map(function (c) {
      var w = g.tws[c] || {};
      var fl = w.risk_flag || 'UNKNOWN';
      return barRow(COHORT_LABEL[c] || c, (w.score || 0) / 100, fmt(w.score, 1), fl === 'CLEAN_VITAL_WINDOW' ? 'is-teal' : (fl === 'MODERATE_CAUTION' ? 'is-amber' : (fl === 'HIGH_OFF_TUMOR_RISK' ? 'is-red' : 'is-slate')));
    }).join('');
    var tumorBars = cohorts.map(function (c) {
      var t = g.tumor[c] || {};
      return barRow(COHORT_LABEL[c] || c, (t.median || 0) / 12, fmt(t.median, 2) + ' / ' + pctTxt(t.pct_positive, 0), '');
    }).join('');
    var tier1 = Object.keys(g.gtex.tier1).map(function (k) { return [k, g.gtex.tier1[k]]; });
    var radarItems = tier1.map(function (p) { return { label: TISSUE_SHORT[p[0]] || p[0], v: p[1] }; });
    var organRadar = radarSvg(radarItems, 8);
    var maxOrgan = tier1.reduce(function (a, b) { return b[1] > a[1] ? b : a; }, tier1[0]);
    var hpaG = (D.hpa || {})[g.symbol] || null;
    var hpaTxt = hpaG ? ((hpaG.protein_tissue_specificity || 'n/a') + (hpaG.tissue_expression_cluster ? ' \u00b7 ' + String(hpaG.tissue_expression_cluster).replace(/^Cluster \d+: /, '') : '')) : 'n/a';
    var tier2 = Object.keys(g.gtex.tier2).map(function (k) { return [k, g.gtex.tier2[k]]; }).sort(function (a, b) { return b[1] - a[1]; });
    var tier2Rows = tier2.slice(0, 5).map(function (p) {
      return barRow(TISSUE_SHORT[p[0]] || p[0], p[1] / 8, fmt(p[1], 2), 'is-slate');
    }).join('');
    var bg = bridgeBySymbol(sym);
    var body =
      '<div class="dr-plain"><span class="dr-plain-tag">In plain words</span>' + esc(plain) + '</div>' +
      '<div class="dr-badges"><span class="badge ' + TIER_BADGE[flag] + '">' + esc(TIER_LABEL[flag] || flag) + '</span>' +
        '<span class="badge badge-role">' + esc(ROLE_LABEL[g.role] || g.role) + '</span>' +
        (bg ? '<span class="badge badge-strict">' + esc(VERDICT_SHORT[bg.verdict] || bg.verdict) + '</span>' : '') + '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Therapeutic Window Score &middot; 0 to 100</div><div class="dr-bars">' + twsBars + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Tumour median log2 &middot; percent positive</div><div class="dr-bars">' + tumorBars + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Vital organs, tier 1 (log2) &middot; radar, radius 0 to 8</div><div class="dr-radar">' + organRadar + '</div>' +
        '<div class="dr-note">highest organ: ' + esc(TISSUE_SHORT[maxOrgan[0]] || maxOrgan[0]) + ' at ' + fmt(maxOrgan[1], 2) + ' log2 (red ring above 4.5)</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Reference tissues, tier 2 (log2)</div><div class="dr-bars">' + tier2Rows + '</div></div>' +
      '<div class="dr-section"><div class="dr-kv" style="border-top:0"><span>HPA protein evidence</span><b>' + esc(hpaTxt) + '</b></div>' +
        '<div class="dr-kv"><span>UniProt</span><b>' + esc(g.uniprot_human || 'n/a') + '</b></div>' +
        '<div class="dr-kv"><span>Mouse ortholog</span><b>' + esc(g.mouse_symbol || 'n/a') + ' ' + esc(g.uniprot_mouse || '') + '</b></div>' +
        '<div class="dr-kv"><span>Protein length</span><b>' + esc(g.human_protein_len || 'n/a') + ' aa</b></div>' +
        '<div class="dr-kv"><span>Ectodomain</span><b>' + (g.has_ectodomain ? (g.ectodomain_len + ' aa in ' + (g.ectodomain_segments || []).length + ' segments') : 'none annotated') + '</b></div>' +
        '<div class="dr-kv"><span>Ranking replication, GSE118014</span><b>rho ' + fmt((D.sur.meta.replication || {}).spearman_rho, 2) + '</b></div></div>';
    openDrawer(esc(g.symbol) + ' <span class="sub">' + esc(g.mouse_symbol) + ' &middot; ' + esc(ROLE_LABEL[g.role] || g.role) + ' &middot; ' + esc(COHORT_LABEL[cohort]) + '</span>', body);
  }

  function openBridgeDrawer(sym) {
    var g = bridgeBySymbol(sym); if (!g) return;
    var plain = plainBridgeText(g);
    var stageBars = STAGES.map(function (s) {
      var v = (g.stage_median || {})[s];
      return barRow(STAGE_SHORT[STAGES.indexOf(s)], (v || 0) / 13, fmt(v, 2), 'is-teal');
    }).join('');
    var hp = (D.bri.human_progression_GSE73339 || {}).gene_medians || {};
    var h = hp[sym] || null;
    var progHtml = h ? (
      barRow('Primary (n=20)', (h.primary_median || 0) / 13, fmt(h.primary_median, 2), '') +
      barRow('Metastasis (n=9)', (h.metastasis_median || 0) / 13, fmt(h.metastasis_median, 2), 'is-amber')
    ) : '<div class="dr-note">Not measured in GSE73339.</div>';
    var doms = (D.bri.sstr2 && sym === 'SSTR2') ? D.bri.sstr2.domains : null;
    var domHtml = doms ? '<div class="dr-section"><div class="dr-section-title">Identical residues by extracellular domain</div><div class="dr-bars">' +
      doms.map(function (d) { return barRow(d.name + ' ' + d.start + '-' + d.end, (d.identity_pct || 0) / 100, fmt(d.identity_pct, 1) + '%', d.identity_pct >= 85 ? 'is-teal' : 'is-amber'); }).join('') + '</div></div>' : '';
    var body =
      '<div class="dr-plain"><span class="dr-plain-tag">In plain words</span>' + esc(plain) + '</div>' +
      '<div class="dr-badges"><span class="badge badge-role">' + esc(VERDICT_SHORT[g.verdict] || g.verdict) + '</span>' +
        '<span class="badge badge-strict">' + (g.ectodomain_identity_pct === null ? 'identity n/a' : fmt(g.ectodomain_identity_pct, 1) + '% ectodomain identity') + '</span>' +
        (g.assayed_in_GSE73514 ? '' : '<span class="badge badge-tmintra">not on the mouse array</span>') + '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Expression across RIP1-Tag2 stages (log2)</div><div class="dr-bars">' + stageBars + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Human progression (GSE73339)</div><div class="dr-bars">' + progHtml + '</div>' +
        (h ? '<div class="dr-note">Delta metastasis minus primary: ' + fmt(h.delta_met_minus_primary, 2) + ' log2.</div>' : '') + '</div>' +
      domHtml +
      '<div class="dr-section"><div class="dr-kv" style="border-top:0"><span>Tumour vs normal islet (log2 fold change)</span><b>' + fmt(g.tumor_vs_normal_log2fc, 2) + '</b></div>' +
        '<div class="dr-kv"><span>Human / mouse length</span><b>' + g.human_len + ' / ' + g.mouse_len + ' aa</b></div>' +
        '<div class="dr-kv"><span>Ectodomain length</span><b>' + (g.ectodomain_len_human === null ? 'n/a' : g.ectodomain_len_human + ' aa') + '</b></div>' +
        '<div class="dr-kv"><span>Expressed in RIP1-Tag2 tumour</span><b>' + (g.expressed_in_rip1tag2_tumor ? 'yes' : 'no') + '</b></div>' +
        '<div class="dr-kv"><span>Expressed in human PanNET</span><b>' + (g.expressed_in_human_pannet ? 'yes' : 'no') + '</b></div></div>';
    openDrawer(esc(g.symbol) + ' <span class="sub">' + esc(g.mouse_symbol) + ' &middot; cross-species bridge</span>', body);
  }

  function openPeptideDrawer(p) {
    if (!p) return;
    var db = PEPTIDE_DOMAIN[p.domain] || ['badge-tmintra', p.domain];
    var alleles = D.epi.meta.hla_panel;
    var aff = p.affinities_nm || [];
    var affRows = alleles.map(function (al, i) {
      var v = aff[i];
      var cls = v < 50 ? 'is-teal' : (v < 500 ? 'is-amber' : 'is-slate');
      var frac = v ? clamp((4.6 - Math.log10(v)) / 3.9, 0, 1) : 0;
      return barRow(al.replace('HLA-', ''), frac, v ? (v >= 1000 ? Math.round(v / 1000) + 'k' : Math.round(v)) : 'n/a', cls);
    }).join('');
    var presTerm = 1 - clamp((p.best_presentation_percentile || 0) / 2, 0, 1);
    var parts = [
      barRow('Presentation 45%', presTerm, fmt(45 * presTerm, 1), 'is-teal'),
      barRow('ESM-2 pTCR 35%', p.p_tcr || 0, fmt(35 * (p.p_tcr || 0), 1), 'is-amber'),
      barRow('HLA promiscuity 20%', p.hla_promiscuity_fraction || 0, fmt(20 * (p.hla_promiscuity_fraction || 0), 1), 'is-violet')
    ].join('');
    var body =
      '<div class="dr-plain"><span class="dr-plain-tag">In plain words</span>' + esc(plainPeptideText(p)) + '</div>' +
      '<div class="dr-badges"><span class="badge ' + db[0] + '">' + esc(db[1]) + '</span>' +
        '<span class="badge badge-role">' + esc(p.gene) + ' ' + p.start + '-' + p.end + '</span>' +
        '<span class="badge badge-tmintra">' + p.length + ' aa</span>' +
        (p.mouse_identity_pct !== null && p.mouse_identity_pct !== undefined ? '<span class="badge ' + (p.mouse_identity_pct >= 100 ? 'badge-clean' : 'badge-caution') + '">mouse ' + fmt(p.mouse_identity_pct, 0) + '%</span>' : '') +
        '<span class="badge badge-clean">EpiRank ' + fmt(p.epirank, 1) + '</span>' +
        (function () {
          var u = D.uniq && D.uniq.map ? D.uniq.map[p.peptide] : null;
          if (!u) return '';
          if (u[0] === 0) return '<span class="badge badge-clean">unique core in human proteome</span>';
          return '<span class="badge badge-caution">core in ' + u[0] + ' other protein' + (u[0] > 1 ? 's' : '') + (u[1] && u[1].length ? ': ' + esc(u[1].join(', ')) : '') + '</span>';
        })() +
        (function () {
          var io = D.tbl && D.tbl.iedb_overlap_payload ? D.tbl.iedb_overlap_payload[p.peptide] : null;
          if (!io) return '';
          return '<span class="badge badge-strict">IEDB assays: ' + io[0] + ' positive / ' + io[1] + ' negative</span>';
        })() + '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Contribution to the score</div><div class="dr-bars">' + parts + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Predicted IC50 per HLA type (nM, log scale)</div><div class="dr-bars">' + affRows + '</div>' +
        '<div class="dr-note">Under 50 nM strong (teal), under 500 nM weak to moderate (amber), above that unlikely (grey).</div></div>';
    openDrawer(esc(p.peptide) + ' <span class="sub">' + esc(p.gene) + ' &middot; ' + p.start + '-' + p.end + ' &middot; best ' + esc(p.best_allele) + ' ' + fmt(p.best_affinity_nm, 1) + ' nM</span>', body);
  }

  function openResidueDrawer(pos) {
    var r = R[pos]; if (!r) return;
    var covering = D.epi.sstr2_peptides.filter(function (p) { return p.start <= pos && p.end >= pos; })
      .sort(function (a, b) { return b.epirank - a.epirank; }).slice(0, 8);
    var rows = covering.map(function (p) {
      return '<button type="button" class="pep-row" data-pep="' + esc(p.peptide) + '">' + esc(p.peptide) + '<span>' + p.start + '-' + p.end + ' &middot; EpiRank ' + fmt(p.epirank, 1) + '</span></button>';
    }).join('');
    var body =
      '<div class="dr-plain"><span class="dr-plain-tag">In plain words</span>' + esc(plainResidueText(r)) + '</div>' +
      '<div class="dr-badges"><span class="badge badge-strict">' + esc(r.topology) + '</span>' +
        '<span class="badge ' + (r.conserved_mouse ? 'badge-clean' : 'badge-risk') + '">' + (r.conserved_mouse ? 'identical in mouse' : 'different in mouse') + '</span>' +
        '<span class="badge badge-tmintra">residue ' + r.pos + '</span></div>' +
      '<div class="dr-section"><div class="dr-kv" style="border-top:0"><span>Best NET-EpiRank</span><b>' + fmt(r.max_epirank, 1) + '</b></div>' +
        '<div class="dr-kv"><span>Best T-cell probability</span><b>' + fmt(r.max_p_tcr, 3) + '</b></div>' +
        (D.stx && D.stx.rsa ? '<div class="dr-kv"><span>Relative solvent accessibility</span><b>' + fmt(D.stx.rsa[r.pos - 1], 2) + ' (0 buried, 1 exposed)</b></div>' : '') +
        '<div class="dr-kv"><span>Peptides covering this residue</span><b>' + r.n_peptides + '</b></div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Top peptides covering residue ' + pos + '</div>' + (rows || '<div class="dr-note">No peptide window covers this position.</div>') + '</div>';
    openDrawer(esc(r.aa + r.pos) + ' <span class="sub">SSTR2 &middot; ' + esc(r.topology) + '</span>', body);
    $$('#drawerBody .pep-row').forEach(function (b) {
      b.addEventListener('click', function () {
        var pep = D.epi.sstr2_peptides.filter(function (p) { return p.peptide === b.dataset.pep; })[0];
        if (pep) openPeptideDrawer(pep);
      });
    });
  }

  // ------------------------------------------------------------------ hero
  function buildHero() {
    var sur = D.sur, epi = D.epi;
    var nGenes = sur.genes.length;
    var nCohort = sur.meta.cohort_n.GEP_NET_ALL_GSE98894;
    var nRep = sur.meta.cohort_n.GSE118014_PanNET;
    var stats = [
      { v: nGenes, l: 'candidate genes', d: '16 CAR-NK targets, 5 NK-cell ligands, 2 NK checkpoints, 5 other genes' },
      { v: nCohort, l: 'human NET transcriptomes', d: 'PanNET 113, siNET 81, rNET 18, plus 33 replication tumours' },
      { v: fmtInt(epi.meta.n_peptides_total), l: 'peptides scored', d: '7 NET antigens, 4 lengths, 12 HLA supertypes' },
      { v: fmt(epi.validation.auroc, 3), l: 'model AUROC', d: 'out-of-fold, GroupKFold by central 5-mer' }
    ];
    var html = stats.map(function (s) {
      var v = String(s.v);
      var suffix = '';
      return '<div class="hstat"><div class="hstat-v">' + esc(v) + suffix + '</div><div class="hstat-l">' + esc(s.l) + '</div><div class="hstat-d">' + esc(s.d) + '</div></div>';
    }).join('');
    var el = $('#heroStats'); if (el) el.innerHTML = html;

    if (window.Atlas3D && window.Atlas3D.available()) {
      inst.hero = window.Atlas3D.mountHeroProtein('heroProtein3d', {
        residues: epi.topology.residues, mode: 'hotspot',
        labels: [{ pos: 193, text: 'ECL2 hotspot' }],
        onHover: function (pos, x, y) {
          if (pos === null) { hideTip(); return; } // residue tip
          var r = R[pos];
          showTip('<b>' + r.aa + r.pos + '</b> <em>' + r.topology + '</em><br>EpiRank ' + fmt(r.max_epirank, 1) + ' &middot; pTCR ' + fmt(r.max_p_tcr, 2) + (r.conserved_mouse ? '<br>identical in mouse' : '<br>different in mouse'), x, y);
        },
        onPick: function (pos) { openResidueDrawer(pos); }
      });
    }
    if (!inst.hero) {
      var card = $('#heroSceneCard');
      if (card) {
        var db = card.querySelector('#heroProtein3d');
        if (db) db.innerHTML = '<div class="scene-fallback">The 3D receptor view needs WebGL. Every number is still in the charts below.</div>';
      }
      var hint = $('#heroSceneHint'); if (hint) hint.style.display = 'none';
    }
  }

  // ------------------------------------------------------------------ tooltip
  function showTip(html, x, y) {
    var tip = $('#tip'); if (!tip) return;
    tip.innerHTML = html;
    tip.style.left = Math.max(90, Math.min(window.innerWidth - 90, x)) + 'px';
    tip.style.top = Math.max(70, y - 4) + 'px';
    tip.classList.add('on');
  }
  function hideTip() { var tip = $('#tip'); if (tip) tip.classList.remove('on'); }

  // ------------------------------------------------------------------ step 01 safety
  function genePoint(g, cohort) {
    var t = g.tumor[cohort] || {};
    var tw = g.tws[cohort] || {};
    return { symbol: g.symbol, vital: g.gtex.max_tier1, median: t.median, pct: t.pct_positive, tws: tw.score, flag: tw.risk_flag || g.risk_flag || 'UNKNOWN' };
  }

  function renderWindowScatter() {
    var cohort = state.cohort;
    var genes = D.sur.genes.map(function (g) { return { g: g, p: genePoint(g, cohort) }; });
    var ranked = genes.slice().sort(function (a, b) { return (b.p.tws || 0) - (a.p.tws || 0); });
    var labeled = {};
    ranked.slice(0, 4).forEach(function (x) { labeled[x.g.symbol] = 1; });
    ['SSTR2'].forEach(function (s) { labeled[s] = 1; });
    var xs = genes.map(function (x) { return x.p.vital; });
    var ys = genes.map(function (x) { return x.p.median; });
    var xMax = Math.ceil(Math.max.apply(null, xs)) + 0.4; var yMin = Math.floor(Math.min.apply(null, ys)) - 0.5; var yMax = Math.max.apply(null, ys) + 0.7;
    var tiers = ['CLEAN_VITAL_WINDOW', 'MODERATE_CAUTION', 'HIGH_OFF_TUMOR_RISK'];
    var traces = tiers.map(function (tier) {
      var sub = genes.filter(function (x) { return (x.p.flag === tier) || (tier === 'HIGH_OFF_TUMOR_RISK' && x.p.flag === 'UNKNOWN'); });
      return {
        type: 'scatter', mode: 'markers+text', name: TIER_SHORT[tier] || tier,
        x: sub.map(function (x) { return x.p.vital; }),
        y: sub.map(function (x) { return x.p.median; }),
        text: sub.map(function (x) { return labeled[x.g.symbol] ? x.g.symbol : ''; }),
        textposition: sub.map(function (x, i) { return x.g.symbol === 'SSTR2' ? 'middle left' : (i % 2 ? 'bottom center' : 'top center'); }),
        textfont: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.ink },
        cliponaxis: false,
        customdata: sub.map(function (x) {
          return [x.g.symbol, ROLE_LABEL[x.g.role] || x.g.role, TISSUE_SHORT[x.g.gtex.max_tier1_tissue] || x.g.gtex.max_tier1_tissue || 'n/a', COHORT_LABEL[cohort], x.p.tws];
        }),
        hovertemplate: '<b>%{customdata[0]}</b> - %{customdata[1]}<br>vital organ max %{x:.2f} (%{customdata[2]})<br>%{customdata[3]} median %{y:.2f} log2<br>%{marker.size}% approx positive &middot; TWS %{customdata[4]:.1f}<extra></extra>',
        marker: {
          size: sub.map(function (x) { return 9 + (x.p.pct || 0) * 0.28; }),
          sizemode: 'diameter', sizemin: 5,
          color: TIER_COLOR[tier] || '#94A3B8', opacity: 0.86,
          line: { color: '#ffffff', width: 1.2 }
        }
      };
    });
    var shapes = [
      { type: 'rect', xref: 'x', yref: 'paper', x0: 0, x1: 2.5, y0: 0, y1: 1, line: { width: 0 }, fillcolor: 'rgba(15,157,140,0.07)', layer: 'below' },
      { type: 'line', xref: 'x', yref: 'paper', x0: 2.5, x1: 2.5, y0: 0, y1: 1, line: { color: C.amber, width: 1.4, dash: 'dash' } },
      { type: 'line', xref: 'x', yref: 'paper', x0: 4.5, x1: 4.5, y0: 0, y1: 1, line: { color: C.red, width: 1.4, dash: 'dash' } },
      { type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: 3.0, y1: 3.0, line: { color: C.axis, width: 1, dash: 'dot' } }
    ];
    var annotations = [
      { x: 0.1, y: 0.99, xref: 'x', yref: 'paper', yanchor: 'top', text: 'safe window', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.tealInk }, xanchor: 'left' },
      { x: 2.58, y: 0.015, xref: 'x', yref: 'paper', yanchor: 'bottom', text: '2.5', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.amberInk }, xanchor: 'left' },
      { x: 4.58, y: 0.015, xref: 'x', yref: 'paper', yanchor: 'bottom', text: '4.5', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.redInk }, xanchor: 'left' }
    ];
    var layout = baseLayout({
      margin: { l: 56, r: 18, t: 16, b: 46 },
      shapes: shapes, annotations: annotations,
      xaxis: axis({ title: { text: 'highest vital-organ expression  (log2)', font: { size: 11.5, color: C.muted } }, range: [0, xMax], fixedrange: true }),
      yaxis: axis({ title: { text: 'tumour median  (log2)', font: { size: 11.5, color: C.muted } }, range: [yMin, yMax], fixedrange: true }),
      uirevision: 'window'
    });
    plot($('#plotWindow'), traces, layout);
    $('#subWindow').textContent = COHORT_LABEL[cohort] + ' \u00b7 ' + (D.sur.meta.cohort_n[cohort === 'GSE118014' ? 'GSE118014_PanNET' : (cohort === 'PanNET' ? 'PanNET_GSE98894' : (cohort === 'siNET' ? 'siNET_GSE98894' : 'rNET_GSE98894'))] || '') + ' tumours \u00b7 9 vital organs';
    var pw = $('#plotWindow');
    if (pw && pw.removeAllListeners) pw.removeAllListeners('plotly_click');
    if (pw && pw.on) pw.on('plotly_click', function (ev) { var p = ev.points && ev.points[0]; if (p) openGeneDrawer(p.customdata[0]); });
  }

  function renderRank() {
    var cohort = state.cohort;
    var rows = D.sur.genes.map(function (g) { return { sym: g.symbol, tws: (g.tws[cohort] || {}).score || 0, flag: (g.tws[cohort] || {}).risk_flag || 'UNKNOWN' }; })
      .sort(function (a, b) { return b.tws - a.tws; }).slice(0, 14);
    rows.reverse(); // Plotly draws bottom-up
    var trace = {
      type: 'bar', orientation: 'h', x: rows.map(function (r) { return r.tws; }), y: rows.map(function (r) { return r.sym; }),
      marker: { color: rows.map(function (r) { return TIER_COLOR[r.flag] || '#94A3B8'; }), line: { width: 0 } },
      text: rows.map(function (r) { return fmt(r.tws, 1); }), textposition: 'outside',
      textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 },
      cliponaxis: false, customdata: rows.map(function (r) { return r.sym; }),
      hovertemplate: '<b>%{y}</b> &middot; TWS %{x:.1f}<extra></extra>'
    };
    var layout = baseLayout({
      margin: { l: 64, r: 34, t: 8, b: 32 },
      xaxis: axis({ title: { text: 'Therapeutic Window Score', font: { size: 11, color: C.muted } }, range: [0, 104], fixedrange: true }),
      yaxis: axis({ type: 'category', tickfont: { family: 'IBM Plex Mono, monospace', size: 10.5, color: C.ink2 }, fixedrange: true, showline: false }),
      bargap: 0.38
    });
    var el = $('#plotRank');
    plot(el, [trace], layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var p = ev.points && ev.points[0]; if (p) openGeneDrawer(p.customdata); });
  }

  function renderHeatmap() {
    var cohort = state.cohort;
    var genes = D.sur.genes.slice().sort(function (a, b) { return ((b.tws[cohort] || {}).score || 0) - ((a.tws[cohort] || {}).score || 0); });
    var tumourCols = ['PanNET', 'siNET', 'rNET', 'GSE118014'];
    var tier1Keys = Object.keys(D.sur.genes[0].gtex.tier1);
    var tier2Keys = Object.keys(D.sur.genes[0].gtex.tier2);
    var cols = tumourCols.map(function (c) { return COHORT_LABEL[c]; })
      .concat(tier1Keys.map(function (k) { return HEAT_SHORT[k] || k; }))
      .concat(tier2Keys.map(function (k) { return HEAT_SHORT[k] || k; }));
    var z = [], txt = [], cd = [];
    genes.forEach(function (g) {
      var zr = tumourCols.map(function (c) { return (g.tumor[c] || {}).median; });
      tier1Keys.forEach(function (k) { zr.push(g.gtex.tier1[k]); });
      tier2Keys.forEach(function (k) { zr.push(g.gtex.tier2[k]); });
      z.push(zr);
      txt.push(zr.map(function () { return ''; }));
      cd.push(cols.map(function (cn) { return [g.symbol, cn]; }));
    });
    var trace = {
      type: 'heatmap', z: z, x: cols, y: genes.map(function (g) { return g.symbol; }),
      colorscale: [[0, '#F5F7FC'], [0.22, '#D5E0FF'], [0.5, '#86A6FF'], [0.78, '#3358E8'], [1, '#0E1A5E']],
      zmin: 0, zmax: 11, customdata: cd, hoverongaps: false,
      hovertemplate: '<b>%{customdata[0]}</b> &middot; %{customdata[1]}<br>%{z:.2f} log2<extra></extra>',
      colorbar: {
        title: { text: 'log2', font: { size: 10, color: C.muted } }, thickness: 10, len: 0.55, y: 0.78,
        tickfont: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.muted }, outlinewidth: 0
      },
      xgap: 2, ygap: 2
    };
    var shapes = [
      { type: 'line', xref: 'x', yref: 'paper', x0: 3.5, x1: 3.5, y0: 0, y1: 1, line: { color: C.ink, width: 1.4 } },
      { type: 'line', xref: 'x', yref: 'paper', x0: 12.5, x1: 12.5, y0: 0, y1: 1, line: { color: C.axis, width: 1, dash: 'dot' } }
    ];
    var annotations = [
      { x: 1.5, y: 1.006, xref: 'x', yref: 'paper', yanchor: 'bottom', text: 'tumours', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.blueInk } },
      { x: 8.5, y: 1.006, xref: 'x', yref: 'paper', yanchor: 'bottom', text: 'tier 1 vital organs', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.redInk } },
      { x: 16.2, y: 1.006, xref: 'x', yref: 'paper', yanchor: 'bottom', text: 'reference tissues', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.muted } }
    ];
    var layout = baseLayout({
      margin: { l: 72, r: 14, t: 34, b: 58 },
      xaxis: axis({ tickangle: 0, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.2, color: C.muted }, side: 'bottom', fixedrange: true, showgrid: false }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 }, fixedrange: true, showline: false, autorange: 'reversed' }),
      shapes: shapes, annotations: annotations, hovermode: 'closest'
    });
    var el = $('#plotHeat');
    plot(el, [trace], layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var p = ev.points && ev.points[0]; if (p && p.customdata) openGeneDrawer(p.customdata[0]); });
  }

  function gutStats(g) {
    var t2 = (g.gtex || {}).tier2 || {};
    var keys = ['Small_Intestine_Terminal_Ileum', 'Colon_Transverse', 'Stomach'];
    var best = null;
    keys.forEach(function (k) { var v = num(t2[k]); if (v !== null && (best === null || v > best.v)) best = { v: v, k: k }; });
    return best;
  }

  function renderSafetyInsights() {
    var cohort = state.cohort;
    var genes = D.sur.genes;
    var c = { CLEAN: 0, MOD: 0, HIGH: 0 };
    genes.forEach(function (g) {
      var f = (g.tws[cohort] || {}).risk_flag || 'UNKNOWN';
      if (f === 'CLEAN_VITAL_WINDOW') c.CLEAN++; else if (f === 'MODERATE_CAUTION') c.MOD++; else c.HIGH++;
    });
    var top = genes.slice().sort(function (a, b) { return ((b.tws[cohort] || {}).score || 0) - ((a.tws[cohort] || {}).score || 0); })[0];
    var rho = (D.sur.meta.replication || {}).spearman_rho;
    // GSE118014 nuance: which gene leads there, and where does the chosen top gene land
    var rep = genes.map(function (g) {
      return { sym: g.symbol, s: num((g.tws.GSE118014 || {}).score), p: num((g.tumor.GSE118014 || {}).pct_positive) };
    }).filter(function (r) { return r.s !== null; }).sort(function (a, b) { return b.s - a.s; });
    var repTop = rep[0] || { sym: 'n/a', s: 0, p: 0 };
    var topIdx = -1;
    rep.forEach(function (r, i) { if (r.sym === top.symbol) topIdx = i; });
    var repTxt = 'Spearman replication of the 28-gene ranking in GSE118014 (n=33). In that cohort ' + repTop.sym + ' ranks first' + (topIdx >= 0 ? ' and ' + top.symbol + ' falls to ' + (topIdx + 1) + 'th (' + fmt(rep[topIdx].s, 1) + ', ' + pctTxt(rep[topIdx].p) + ' positive), so the top target is cohort-sensitive' : '');
    // gut caveat: CAR targets whose normal gut (ileum / colon / stomach) reads above 5.0 log2
    var gutGenes = genes.filter(function (g) { return g.role === 'CAR_Target'; }).map(function (g) { return { sym: g.symbol, gut: gutStats(g) }; })
      .filter(function (x) { return x.gut && x.gut.v > 5.0; })
      .sort(function (a, b) { return b.gut.v - a.gut.v; });
    var gutTxt = gutGenes.length
      ? ('normal gut above 5.0 log2 in ' + gutGenes.slice(0, 4).map(function (x) { return x.sym + ' ' + fmt(x.gut.v, 1); }).join(', ') + ': on-target GI risk the vital-organ window does not capture')
      : 'no CAR target exceeds 5.0 log2 in normal gut';
    var items = [
      { dot: C.teal, big: c.CLEAN + '', txt: 'clean windows of ' + genes.length + ' genes in ' + COHORT_LABEL[cohort] + ' (' + c.MOD + ' moderate caution, ' + c.HIGH + ' high risk)' },
      { dot: C.blue, big: top.symbol, txt: 'best window: TWS ' + fmt(top.tws[cohort].score, 1) + ', ' + pctTxt(top.tumor[cohort].pct_positive) + ' of tumours positive, highest vital organ ' + fmt(top.gtex.max_tier1, 2) },
      { dot: C.violet, big: fmt(rho, 2), txt: repTxt },
      { dot: C.amber, big: 'GI', txt: 'gut caveat: ' + gutTxt }
    ];
    var html = items.map(function (it) {
      return '<div class="insight"><i style="background:' + it.dot + '"></i><b>' + esc(it.big) + '</b><span>' + esc(it.txt) + '</span></div>';
    }).join('');
    $('#safetyInsights').innerHTML = html;
    var ans = $('#answerSafety');
    if (ans) {
      var g0 = gutGenes[0];
      ans.innerHTML = 'In ' + esc(COHORT_LABEL[cohort]) + ', <b>' + esc(top.symbol) + '</b> has the widest vital-organ window (TWS ' + fmt(top.tws[cohort].score, 1) + '). Only <b>' + c.CLEAN + ' of ' + genes.length + '</b> genes stay under 2.5 in all nine vital organs, so the safe list is short. ' +
        (g0 ? 'Gut caveat: ' + esc(g0.sym) + ' reads ' + fmt(g0.gut.v, 1) + ' log2 in normal ' + esc(String(TISSUE_SHORT[g0.gut.k] || g0.gut.k).toLowerCase()) + ' (GTEx tier-2), an on-target GI risk that the vital-organ check does not capture' + (topIdx >= 0 && rep.length ? '; and the top target is cohort-sensitive (rank ' + (topIdx + 1) + ' in GSE118014, where ' + esc(repTop.sym) + ' leads).' : '.') : '');
    }
  }

  function mountWindow3D(force) {
    if (!state.window3d && !force) return;
    if (!window.Atlas3D || !window.Atlas3D.available()) { toast('3D needs WebGL in this browser'); return null; }
    var el = $('#sceneWindow'); if (!el) return null;
    if (inst.windowScene) { try { inst.windowScene.dispose(); } catch (e) { /* noop */ } inst.windowScene = null; }
    el.innerHTML = '';
    var genes = D.sur.genes.map(function (g) { return genePoint(g, state.cohort); });
    inst.windowScene = window.Atlas3D.mountWindow(el, {
      genes: genes,
      onHover: function (sym, x, y) {
        if (!sym) { hideTip(); return; }
        var g = geneBySymbol(sym); var p = genePoint(g, state.cohort);
        showTip('<b>' + sym + '</b> <em>' + (TIER_SHORT[p.flag] || p.flag) + '</em><br>vital max ' + fmt(p.vital, 2) + ' &middot; tumour ' + fmt(p.median, 2) + '<br>' + pctTxt(p.pct) + ' positive &middot; TWS ' + fmt(p.tws, 1), x, y);
      },
      onPick: function (sym) { hideTip(); openGeneDrawer(sym); }
    });
    var leg = $('#sceneWindowLegend');
    if (leg) leg.innerHTML = '<span><i style="background:' + C.teal + '"></i>clean window</span><span><i style="background:' + C.amber + '"></i>moderate caution</span><span><i style="background:' + C.red + '"></i>high off-tumour risk</span><span>up = tumour median &middot; left = vital-organ max &middot; depth = percent positive &middot; size = TWS</span>';
    return inst.windowScene;
  }

  function buildSafety() {
    renderWindowScatter();
    renderRank();
    renderHeatmap();
    renderSafetyInsights();
    renderMetastasis();
    renderHpa();
    renderScorecard();
    initPlayground();

    $$('#cohortSeg button').forEach(function (b) {
      b.addEventListener('click', function () {
        state.cohort = b.dataset.cohort;
        $$('#cohortSeg button').forEach(function (x) { x.classList.toggle('is-on', x === b); });
        renderWindowScatter();
        renderRank();
        renderHeatmap();
        renderSafetyInsights();
        renderScorecard();
        renderPlayground();
        if (state.window3d) mountWindow3D(true);
      });
    });
    var btn3d = $('#btnWindow3d');
    if (btn3d) {
      btn3d.addEventListener('click', function () {
        var on = !state.window3d;
        if (on && !(window.Atlas3D && window.Atlas3D.available())) { toast('3D needs WebGL in this browser'); return; }
        state.window3d = on;
        btn3d.setAttribute('aria-pressed', on ? 'true' : 'false');
        btn3d.textContent = on ? '2D chart' : '3D view';
        $('#plotWindow').hidden = on;
        $('#window3d').hidden = !on;
        if (on) {
          requestAnimationFrame(function () { mountWindow3D(true); });
        } else {
          if (inst.windowScene) { try { inst.windowScene.dispose(); } catch (e) { /* noop */ } inst.windowScene = null; }
          $('#sceneWindow').innerHTML = '';
        }
      });
    }
  }

  // ------------------------------------------------------------------ step 02 mouse
  function trajGenes() {
    // chips: CAR targets and NK-side genes with stage data, top 12 by insulinoma median, always reserving SSTR2, TGFB1, PVR and ULBP1
    var roles = { CAR_Target: 1, NK_Ligand: 1, NK_Checkpoint: 1, TIME_Suppressor: 1, Cytokine_Armoring: 1 };
    var arr = D.bri.genes.filter(function (g) { return roles[g.role] && g.stage_median && g.stage_median['Insulinoma Tumor'] !== null; });
    arr.sort(function (a, b) { return b.stage_median['Insulinoma Tumor'] - a.stage_median['Insulinoma Tumor']; });
    var out = [];
    ['SSTR2', 'TGFB1', 'PVR', 'ULBP1'].forEach(function (sym) {
      var g = arr.filter(function (x) { return x.symbol === sym; })[0];
      if (g) out.push(g);
    });
    arr.forEach(function (g) { if (out.length < 12 && out.indexOf(g) < 0) out.push(g); });
    return out;
  }

  function renderTraj() {
    var genes = trajGenes();
    var yAll = [];
    genes.forEach(function (g) { if (state.trajOn[g.symbol]) STAGES.forEach(function (s) { var v = g.stage_median[s]; if (v !== null && v !== undefined) yAll.push(v); }); });
    if (!yAll.length) { genes.forEach(function (g) { STAGES.forEach(function (s) { var v = g.stage_median[s]; if (v !== null && v !== undefined) yAll.push(v); }); }); }
    var yMin = Math.floor(Math.min.apply(null, yAll)) - 0.5;
    var yMax = Math.ceil(Math.max.apply(null, yAll)) + 0.5;
    var traces = [];
    var colorIdx = 0;
    genes.forEach(function (g) {
      var color = TRAJ_COLORS[colorIdx % TRAJ_COLORS.length]; colorIdx++;
      if (!state.trajOn[g.symbol]) return;
      traces.push({
        type: 'scatter', mode: 'lines+markers', name: g.symbol,
        x: [0, 1, 2, 3, 4], y: STAGES.map(function (s) { return g.stage_median[s]; }),
        line: { color: color, width: 2.4, shape: 'spline', smoothing: 0.6 },
        marker: { size: 7, color: color, line: { color: '#fff', width: 1.4 } },
        customdata: STAGES.map(function (s) { return [STAGE_SHORT[STAGES.indexOf(s)], g.mouse_symbol]; }),
        hovertemplate: '<b>%{data.name}</b> (%{customdata[1]})<br>%{customdata[0]}: %{y:.2f} log2<extra></extra>'
      });
    });
    var layout = baseLayout({
      margin: { l: 54, r: 14, t: 10, b: 52 },
      xaxis: axis({ type: 'category', tickvals: [0, 1, 2, 3, 4], ticktext: STAGE_TICK, range: [-0.35, 4.35], fixedrange: true, showgrid: false, tickfont: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink2 } }),
      yaxis: axis({ title: { text: 'median log2 expression', font: { size: 11, color: C.muted } }, range: [yMin, yMax], fixedrange: true }),
      shapes: [{ type: 'rect', xref: 'x', yref: 'paper', x0: 1.62, x1: 2.38, y0: 0, y1: 1, line: { width: 0 }, fillcolor: 'rgba(225,144,0,0.13)', layer: 'below' }],
      annotations: [{ x: 2, y: 1, xref: 'x', yref: 'paper', yanchor: 'top', text: 'angiogenic switch', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.amberInk } }]
    });
    plot($('#plotTraj'), traces, layout);
  }

  function renderTrajChips() {
    var genes = trajGenes();
    var wrap = $('#trajChips'); if (!wrap) return;
    var colors = {}; var ci = 0;
    genes.forEach(function (g) { colors[g.symbol] = TRAJ_COLORS[ci % TRAJ_COLORS.length]; ci++; });
    wrap.innerHTML = genes.map(function (g) {
      return '<button type="button" class="gene-chip' + (state.trajOn[g.symbol] ? ' is-on' : '') + '" data-gene="' + esc(g.symbol) + '" aria-pressed="' + (state.trajOn[g.symbol] ? 'true' : 'false') + '"><i style="background:' + colors[g.symbol] + '"></i>' + esc(g.mouse_symbol) + '</button>';
    }).join('');
    $$('.gene-chip', wrap).forEach(function (b) {
      b.addEventListener('click', function () {
        var sym = b.dataset.gene;
        state.trajOn[sym] = !state.trajOn[sym];
        b.classList.toggle('is-on', !!state.trajOn[sym]);
        b.setAttribute('aria-pressed', state.trajOn[sym] ? 'true' : 'false');
        renderTraj();
      });
    });
  }

  function renderQuad() {
    var genes = D.bri.genes.filter(function (g) { return g.ectodomain_identity_pct !== null && g.stage_median && g.stage_median['Insulinoma Tumor'] !== null; });
    var verdicts = Object.keys(VERDICT_COLOR);
    var traces = verdicts.map(function (v) {
      var sub = genes.filter(function (g) { return g.verdict === v; });
      return {
        type: 'scatter', mode: 'markers+text',
        x: sub.map(function (g) { return g.ectodomain_identity_pct; }),
        y: sub.map(function (g) { return g.stage_median['Insulinoma Tumor']; }),
        text: sub.map(function (g) { return (g.role === 'CAR_Target' && String(g.verdict).indexOf('NSG') !== 0) ? g.symbol : ''; }),
        textposition: sub.map(function (g) {
          var pos = { SSTR2: 'middle left', SEZ6: 'middle left', EPHA2: 'middle right', L1CAM: 'middle right', NCAM1: 'top center', ROR1: 'top center', CD276: 'top center', CDH17: 'top center' };
          return pos[g.symbol] || 'top center';
        }),
        textfont: { family: 'IBM Plex Mono, monospace', size: 8.6, color: C.ink },
        cliponaxis: false,
        marker: { size: 12, color: VERDICT_COLOR[v], opacity: 0.9, line: { color: '#fff', width: 1.3 } },
        customdata: sub.map(function (g) { return [g.symbol, VERDICT_SHORT[g.verdict], g.mouse_symbol]; }),
        hovertemplate: '<b>%{customdata[0]}</b> (%{customdata[2]})<br>%{customdata[1]}<br>identity %{x:.1f}% &middot; insulinoma %{y:.2f} log2<extra></extra>'
      };
    });
    var layout = baseLayout({
      margin: { l: 54, r: 16, t: 12, b: 46 },
      xaxis: axis({ title: { text: 'ectodomain identity, human vs mouse (%)', font: { size: 11, color: C.muted } }, range: [10, 105], fixedrange: true }),
      yaxis: axis({ title: { text: 'RIP1-Tag2 insulinoma (log2)', font: { size: 11, color: C.muted } }, range: [4.6, 11], fixedrange: true }),
      shapes: [
        { type: 'line', xref: 'x', yref: 'paper', x0: 85, x1: 85, y0: 0, y1: 1, line: { color: C.ink, width: 1.2, dash: 'dash' } },
        { type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: 5.0, y1: 5.0, line: { color: C.ink, width: 1.2, dash: 'dash' } }
      ],
      annotations: [
        { x: 0.99, y: 0.99, xref: 'paper', yref: 'paper', xanchor: 'right', yanchor: 'top', text: 'one binder, two species', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.tealInk } },
        { x: 0.01, y: 0.99, xref: 'paper', yref: 'paper', xanchor: 'left', yanchor: 'top', text: 'mouse surrogate needed', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.amberInk } },
        { x: 0.015, y: 0.12, xref: 'paper', yref: 'paper', xanchor: 'left', text: 'xenograft only', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.violetInk } }
      ]
    });
    var el = $('#plotQuad');
    plot(el, traces, layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var p = ev.points && ev.points[0]; if (p && p.customdata) openBridgeDrawer(p.customdata[0]); });
  }

  function renderDomains() {
    var doms = (D.bri.sstr2 || {}).domains || [];
    var rows = doms.slice().reverse();
    var trace = {
      type: 'bar', orientation: 'h',
      x: rows.map(function (d) { return d.identity_pct; }),
      y: rows.map(function (d) { return d.name + '  ' + d.start + '-' + d.end; }),
      marker: { color: rows.map(function (d) { return d.identity_pct >= 85 ? C.teal : C.amber; }) },
      text: rows.map(function (d) { return fmt(d.identity_pct, 1) + '%'; }), textposition: 'outside',
      textfont: { family: 'IBM Plex Mono, monospace', size: 10.5, color: C.ink },
      cliponaxis: false,
      hovertemplate: '<b>%{y}</b><br>identity %{x:.1f}%<extra></extra>'
    };
    var layout = baseLayout({
      margin: { l: 108, r: 42, t: 26, b: 34 },
      xaxis: axis({ title: { text: 'identical residues, human vs mouse (%)', font: { size: 11, color: C.muted } }, range: [0, 118], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10.5, color: C.ink2 }, fixedrange: true, showline: false }),
      shapes: [{ type: 'line', xref: 'x', yref: 'paper', x0: 85, x1: 85, y0: 0, y1: 1, line: { color: C.ink, width: 1.2, dash: 'dash' } }],
      annotations: [{ x: 85, y: 1.015, xref: 'x', yref: 'paper', yanchor: 'bottom', text: '85% rule', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.ink2 } }],
      bargap: 0.42
    });
    plot($('#plotDomains'), [trace], layout);
  }

  function buildBridge() {
    var genes = trajGenes();
    var defaults = genes.slice(0, 4).map(function (g) { return g.symbol; });
    if (defaults.indexOf('SSTR2') < 0) {
      var s = genes.filter(function (g) { return g.symbol === 'SSTR2'; })[0];
      if (s) defaults[defaults.length - 1] = 'SSTR2';
    }
    defaults.forEach(function (s) { state.trajOn[s] = true; });
    renderTrajChips();
    renderTraj();
    renderQuad();
    renderDomains();
    renderVerdictSankey();
    var ans = $('#answerMouse');
    if (ans) {
      var car = D.bri.genes.filter(function (g) { return g.role === 'CAR_Target'; });
      var cr = car.filter(function (g) { return g.verdict === 'Cross-Reactive scFv Candidate'; }).length;
      var rs = car.filter(function (g) { return g.verdict === 'Requires Murine Surrogate scFv'; }).length;
      var xg = car.filter(function (g) { return String(g.verdict).indexOf('NSG') === 0; }).length;
      var sstr2 = bridgeBySymbol('SSTR2');
      ans.innerHTML = '<b>' + cr + ' of ' + car.length + '</b> CAR-NK targets can use one cross-reactive binder (at least 85% identity and switched on in RIP1-Tag2). <b>' + rs + '</b> need a mouse surrogate and <b>' + xg + '</b> are xenograft-only. SSTR2 is the exception: its whole ectodomain is ' + fmt(sstr2.ectodomain_identity_pct, 1) + '% identical, but the loops ECL1 and ECL2 are 100%.';
    }
  }

  // ------------------------------------------------------------------ step 03 vaccine
  function residueTip(pos, x, y) {
    if (pos === null) { hideTip(); return; }
    var r = R[pos];
    showTip('<b>' + r.aa + r.pos + '</b> <em>' + r.topology + '</em><br>EpiRank ' + fmt(r.max_epirank, 1) + ' &middot; pTCR ' + fmt(r.max_p_tcr, 2) + (r.conserved_mouse ? '<br>identical in mouse' : '<br>different in mouse'), x, y);
  }

  function proteinLegend() {
    var leg = $('#proteinLegend'); if (!leg) return;
    var common = '<span><i style="background:' + C.blue + '"></i>extracellular loop</span><span><i style="background:#98A3B8"></i>transmembrane</span><span><i style="background:#B7A6F5"></i>intracellular</span>';
    if (state.proteinMode === 'conserved') {
      leg.innerHTML = common + '<span><i style="background:' + C.teal + '"></i>identical in mouse (79)</span><span><i style="background:' + C.red + '"></i>different (15)</span>';
    } else if (state.proteinMode === 'rsa') {
      leg.innerHTML = '<span><i style="background:#9AA3B5"></i>buried</span><span class="ramp"><i style="background:linear-gradient(90deg,#9AA3B5,#2E5BFF)"></i>exposed (solvent accessibility)</span><span>AlphaFold model, Shrake-Rupley</span>';
    } else if (state.proteinMode === 'fit') {
      leg.innerHTML = common + '<span><i style="background:#14161A"></i>C-alpha of experimental 7XNA (286 of 293 residues, C-alpha RMSD 3.4 A over all)</span>';
    } else {
      leg.innerHTML = common + '<span><i style="background:' + C.amber + '"></i>hotspot sphere: bigger, redder = higher EpiRank</span>';
    }
  }

  function buildVaccine() {
    var epi = D.epi;
    if (window.Atlas3D && window.Atlas3D.available()) {
      inst.protein = window.Atlas3D.mountProtein('protein3d', {
        residues: epi.topology.residues, mode: state.proteinMode,
        rsa: (D.stx && D.stx.rsa) || null, exp: (D.stx && D.stx.exp) || null,
        labels: [{ pos: 193, text: 'ECL2', dx: 16, dy: -4 }, { pos: 111, text: 'ECL1', dx: -66, dy: -8 }],
        onHover: residueTip, onPick: function (pos) { hideTip(); openResidueDrawer(pos); }
      });
    }
    if (!inst.protein) {
      var p3 = $('#protein3d');
      if (p3) p3.innerHTML = '<div class="scene-fallback">The 3D receptor view needs WebGL. The residue track and heatmap below carry the same data.</div>';
    }
    if (window.Atlas3D && window.Atlas3D.reducedMotion && window.Atlas3D.reducedMotion()) { state.proteinSpin = false; }
    var spinBtn = $('#proteinSpin');
    function spinLabel() { if (spinBtn) { spinBtn.textContent = state.proteinSpin ? 'Pause spin' : 'Resume spin'; spinBtn.setAttribute('aria-pressed', state.proteinSpin ? 'true' : 'false'); } }
    spinLabel();
    if (spinBtn) spinBtn.addEventListener('click', function () {
      state.proteinSpin = !state.proteinSpin;
      if (inst.protein) inst.protein.setSpin(state.proteinSpin);
      spinLabel();
    });
    $$('#proteinMode button').forEach(function (b) {
      b.addEventListener('click', function () {
        state.proteinMode = b.dataset.mode;
        $$('#proteinMode button').forEach(function (x) { x.classList.toggle('is-on', x === b); });
        if (inst.protein) inst.protein.setMode(state.proteinMode);
        proteinLegend();
      });
    });
    proteinLegend();

    renderResidueTrack();
    renderHlaHeatmap();
    renderTopPeptides();
    renderPopCov();
    renderUniq();
    initPepTable();
    initScorer();

    var top = D.epi.peptides.slice().sort(function (a, b) { return b.epirank - a.epirank; })[0];
    var topS = D.epi.sstr2_peptides.slice().sort(function (a, b) { return b.epirank - a.epirank; })[0];
    var ans = $('#answerVaccine');
    if (ans) {
      ans.innerHTML = 'Best overall: <b>' + esc(top.peptide) + '</b> from ' + esc(top.gene) + ' (EpiRank ' + fmt(top.epirank, 1) + '; ' + esc(top.best_allele) + ' at ' + fmt(top.best_affinity_nm, 0) + ' nM). The best SSTR2 peptide is <b>' + esc(topS.peptide) + '</b> (EpiRank ' + fmt(topS.epirank, 1) + '; ' + (topS.mouse_identity_pct === 100 ? '100% identical in mouse' : 'mouse ' + fmt(topS.mouse_identity_pct, 0) + '%') + '), and the scorer below tests any sequence you type.';
    }
  }

  function renderResidueTrack() {
    var epi = D.epi;
    var res = epi.topology.residues;
    var xs = res.map(function (r) { return r.pos; });
    var ys = res.map(function (r) { return r.max_epirank; });
    // local peaks for markers
    var peaks = [];
    for (var i = 1; i < res.length - 1; i++) {
      if (res[i].max_epirank >= 60 && res[i].max_epirank >= res[i - 1].max_epirank && res[i].max_epirank >= res[i + 1].max_epirank) {
        if (!peaks.length || res[i].pos - peaks[peaks.length - 1].pos > 6) peaks.push(res[i]);
      }
    }
    var topPeakIdx = {};
    peaks.slice().sort(function (a, b) { return b.max_epirank - a.max_epirank; }).slice(0, 5).forEach(function (r) { topPeakIdx[r.pos] = 1; });
    // band shapes for topology
    var bands = [];
    var segs = [];
    var cur = null;
    res.forEach(function (r) {
      var key = r.topology === 'Extracellular' ? 'ext' : (r.topology === 'Transmembrane' ? 'tm' : null);
      if (!key) { if (cur) { segs.push(cur); cur = null; } return; }
      if (cur && cur.key === key) cur.end = r.pos;
      else { if (cur) segs.push(cur); cur = { key: key, start: r.pos, end: r.pos }; }
    });
    if (cur) segs.push(cur);
    segs.forEach(function (s) {
      bands.push({ type: 'rect', xref: 'x', yref: 'paper', x0: s.start - 0.5, x1: s.end + 0.5, y0: 0, y1: 1, line: { width: 0 }, fillcolor: s.key === 'tm' ? 'rgba(100,116,139,0.10)' : 'rgba(46,91,255,0.08)', layer: 'below' });
    });
    var domAnns = ((epi.topology.domains) || []).map(function (d) {
      return { x: (d.start + d.end) / 2, y: 1, xref: 'x', yref: 'paper', yanchor: 'top', text: d.name, showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: d.identity_pct >= 85 ? C.tealInk : C.blueInk } };
    });
    var traceArea = {
      type: 'scatter', mode: 'lines', x: xs, y: ys,
      line: { color: C.blue, width: 1.5, shape: 'spline', smoothing: 0.5 },
      fill: 'tozeroy', fillcolor: 'rgba(46,91,255,0.13)',
      customdata: res.map(function (r) { return [r.pos, r.aa, r.topology, r.conserved_mouse ? 'conserved' : 'mouse differs', r.max_p_tcr]; }),
      hovertemplate: '<b>%{customdata[1]}%{customdata[0]}</b> &middot; %{customdata[2]}<br>best EpiRank %{y:.1f} &middot; pTCR %{customdata[4]:.2f}<br>%{customdata[3]}<extra></extra>'
    };
    var tracePeaks = {
      type: 'scatter', mode: 'markers+text',
      x: peaks.map(function (r) { return r.pos; }), y: peaks.map(function (r) { return r.max_epirank; }),
      text: peaks.map(function (r) { return topPeakIdx[r.pos] ? (r.aa + r.pos) : ''; }),
      textposition: 'top center', textfont: { family: 'IBM Plex Mono, monospace', size: 8.6, color: C.ink },
      marker: { size: 6, color: C.blue, line: { color: '#fff', width: 1 } },
      customdata: peaks.map(function (r) { return r.pos; }),
      hovertemplate: '<b>%{text}</b><br>EpiRank %{y:.1f}<extra></extra>',
      cliponaxis: false
    };
    var layout = baseLayout({
      margin: { l: 50, r: 14, t: 26, b: 42 },
      xaxis: axis({ title: { text: 'SSTR2 residue', font: { size: 11, color: C.muted } }, range: [1, 369], fixedrange: true, zeroline: false }),
      yaxis: axis({ title: { text: 'best NET-EpiRank', font: { size: 11, color: C.muted } }, range: [0, 82], fixedrange: true }),
      shapes: bands, annotations: domAnns, hovermode: 'closest'
    });
    var el = $('#plotResidTrack');
    plot(el, [traceArea, tracePeaks], layout);
    var ri = $('#residInsights');
    if (ri) {
      var topR = res.slice().sort(function (a, b) { return b.max_epirank - a.max_epirank; })[0];
      var nExt = epi.meta.counts_by_domain ? epi.meta.counts_by_domain.Strict_Extracellular : null;
      var nCons = res.filter(function (r) { return r.topology === 'Extracellular' && r.conserved_mouse; }).length;
      var nExtRes = res.filter(function (r) { return r.topology === 'Extracellular'; }).length;
      ri.innerHTML =
        '<div class="insight"><i style="background:' + C.blue + '"></i><b>' + fmt(topR.max_epirank, 1) + '</b><span>peak EpiRank at ' + esc(topR.aa + topR.pos) + ' (' + esc(topR.topology.toLowerCase()) + ')</span></div>' +
        '<div class="insight"><i style="background:' + C.violet + '"></i><b>' + fmtInt(nExt) + '</b><span>strictly extracellular peptide windows scored across 7 antigens</span></div>' +
        '<div class="insight"><i style="background:' + C.teal + '"></i><b>' + nCons + '/' + nExtRes + '</b><span>ext. residues identical in mouse; ECL1 and ECL2 complete</span></div>';
    }
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var p = ev.points && ev.points[0]; if (!p) return; var pos = p.customdata; if (Array.isArray(pos)) pos = pos[0]; if (pos) openResidueDrawer(Number(pos)); });
  }

  function renderHlaHeatmap() {
    var epi = D.epi;
    var hla = epi.meta.hla_panel;
    var short = hla.map(function (a) { return a.replace('HLA-', '').split(':')[0]; });
    var top = epi.peptides.slice().sort(function (a, b) { return b.epirank - a.epirank; }).slice(0, 16);
    var z = [], txt = [], cd = [];
    top.forEach(function (p) {
      z.push((p.affinities_nm || []).map(function (v) { return v ? Math.log10(v) : null; }));
      txt.push((p.affinities_nm || []).map(function (v) { return (v && v < 500) ? (v < 10 ? fmt(v, 1) : (v >= 100 ? Math.round(v) : fmt(v, 0))) : ''; }));
      cd.push(hla.map(function (h, i) { return [p.peptide, p.gene, h, (p.affinities_nm || [])[i]]; }));
    });
    var trace = {
      type: 'heatmap', z: z, x: short, y: top.map(function (p) { return p.peptide + ' \u00b7 ' + p.gene; }),
      colorscale: [[0, '#0B2464'], [0.28, '#2E5BFF'], [0.55, '#7C9BFF'], [0.78, '#C6D6FF'], [1, '#EEF3FF']],
      zmin: 0.6, zmax: 4.5,
      text: txt, texttemplate: '%{text}', textfont: { family: 'IBM Plex Mono, monospace', size: 8.5, color: '#fff' },
      customdata: cd, hoverongaps: false,
      hovertemplate: '<b>%{customdata[0]}</b> &middot; %{customdata[1]}<br>%{customdata[2]} &middot; IC50 %{customdata[3]} nM<extra></extra>',
      colorbar: {
        title: { text: 'IC50', font: { size: 10, color: C.muted } }, thickness: 10, len: 0.6, y: 0.65,
        tickvals: [1, 2, 3, 4], ticktext: ['10 nM', '100 nM', '1 uM', '10 uM'],
        tickfont: { family: 'IBM Plex Mono, monospace', size: 9, color: C.muted }, outlinewidth: 0
      },
      xgap: 2, ygap: 2
    };
    var layout = baseLayout({
      margin: { l: 108, r: 14, t: 8, b: 46 },
      xaxis: axis({ tickangle: 0, tickfont: { family: 'IBM Plex Mono, monospace', size: 9, color: C.muted }, fixedrange: true, showgrid: false, side: 'bottom' }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.2, color: C.ink2 }, fixedrange: true, showline: false, automargin: true })
    });
    var el = $('#plotHla');
    plot(el, [trace], layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) {
      var p = ev.points && ev.points[0]; if (!p) return;
      var pepTxt = String(p.y).split(' \u00b7 ')[0];
      var rec = top.filter(function (x) { return x.peptide === pepTxt; })[0];
      if (rec) openPeptideDrawer(rec);
    });
  }

  function renderTopPeptides() {
    var epi = D.epi;
    var top = epi.peptides.slice().sort(function (a, b) { return b.epirank - a.epirank; }).slice(0, 14).reverse();
    var trace = {
      type: 'bar', orientation: 'h',
      x: top.map(function (p) { return p.epirank; }),
      y: top.map(function (p) { return p.peptide + ' \u00b7 ' + p.gene; }),
      marker: { color: top.map(function (p) { return GENE_COLOR[p.gene] || C.slate; }) },
      text: top.map(function (p) { return fmt(p.epirank, 1); }), textposition: 'outside',
      textfont: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.ink2 },
      cliponaxis: false,
      customdata: top.map(function (p) { return p.peptide; }),
      hovertemplate: '<b>%{y}</b><br>NET-EpiRank %{x:.1f}<extra></extra>'
    };
    var layout = baseLayout({
      margin: { l: 128, r: 38, t: 8, b: 34 },
      xaxis: axis({ title: { text: 'NET-EpiRank', font: { size: 11, color: C.muted } }, range: [0, 100], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.6, color: C.ink2 }, fixedrange: true, showline: false }),
      bargap: 0.36
    });
    var el = $('#plotTopPep');
    plot(el, [trace], layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) {
      var p = ev.points && ev.points[0]; if (!p) return;
      var rec = epi.peptides.filter(function (x) { return x.peptide === p.customdata; })[0];
      if (rec) openPeptideDrawer(rec);
    });
  }

  // ------------------------------------------------------------------ introduction: overview Sankey
  function hexA(hex, a) {
    var h = hex.replace('#', '');
    if (h.length === 3) h = h[0] + h[0] + h[1] + h[1] + h[2] + h[2];
    var n = parseInt(h, 16);
    return 'rgba(' + ((n >> 16) & 255) + ',' + ((n >> 8) & 255) + ',' + (n & 255) + ',' + a + ')';
  }

  function buildIntro() {
    var nodes = [
      { name: 'GSE98894 · 212 NET', c: C.blue },
      { name: 'GSE118014 · 33 PanNET', c: C.blue },
      { name: 'GTEx v10 · 68 tissues', c: C.teal },
      { name: 'RT2 + human · 51 samples', c: C.violet },
      { name: 'UniProt · 56 topologies', c: C.amber },
      { name: 'IEDB · 30,934 peptides', c: C.sky },
      { name: 'MHCflurry · 12 HLA', c: C.sky },
      { name: 'Safety screen', c: C.blue },
      { name: 'Mouse bridge', c: C.violet },
      { name: 'Immunogenicity model', c: C.sky },
      { name: 'Peptide scoring', c: C.sky },
      { name: '5 clean vital windows', c: C.teal },
      { name: '7 cross-reactive · loops 100%', c: C.violet },
      { name: 'AUROC 0.7035', c: C.sky },
      { name: '16,134 peptides scored', c: C.sky },
      { name: '369-residue map', c: C.amber }
    ];
    // schematic: equal ribbon widths keep every source legible; real counts are in the labels
    var links = [
      [0, 7, 1], [1, 7, 1], [2, 7, 1], [4, 7, 1],
      [3, 8, 1], [4, 8, 1],
      [5, 9, 1], [9, 13, 1],
      [9, 10, 1], [6, 10, 1],
      [7, 11, 1], [8, 12, 1],
      [10, 14, 1], [10, 15, 1]
    ];
    var trace = {
      type: 'sankey', arrangement: 'snap',
      node: {
        label: nodes.map(function (n) { return n.name; }),
        color: nodes.map(function (n) { return n.c; }),
        pad: 14, thickness: 14,
        line: { width: 0 },
        hoverlabel: { bgcolor: '#14161A', font: { family: 'DM Sans, sans-serif', size: 12, color: '#fff' } }
      },
      link: {
        source: links.map(function (l) { return l[0]; }),
        target: links.map(function (l) { return l[1]; }),
        value: links.map(function (l) { return l[2]; }),
        color: links.map(function (l) { return hexA(nodes[l[0]].c, 0.22); }),
        hovertemplate: '%{source.label} &rarr; %{target.label}<extra></extra>'
      },
      textfont: { family: 'DM Sans, system-ui, sans-serif', size: 12, color: '#14161A' }
    };
    var layout = baseLayout({
      margin: { l: 8, r: 8, t: 8, b: 8 }, hovermode: 'closest',
      font: { family: 'DM Sans, system-ui, sans-serif', size: 12, color: C.ink }
    });
    plot($('#plotSankey'), [trace], layout);
    var ans = $('#answerIntro');
    if (ans) ans.innerHTML = 'Four public sources in, three ranked answers out: <b>212 GEP-NET</b> and <b>33 PanNET</b> transcriptomes, <b>68</b> normal tissues, <b>51</b> mouse and human progression samples and <b>30,934</b> IEDB peptides. Everything downstream is computed from them; nothing is experimental.';
  }

  // ------------------------------------------------------------------ methods: IEDB Sankey, robustness, leave-one-out
  function buildIedbSankey() {
    var nodes = [
      { name: 'IEDB assays · 126,289', c: '#64748B' },
      { name: 'Clean 8-11mers · 74,323', c: C.blue },
      { name: 'Majority-vote calls · 51,770', c: C.blue },
      { name: 'Unique peptides · 30,934', c: C.sky },
      { name: 'Positive 11,883 · negative 19,051', c: C.teal }
    ];
    var links = [[0, 1, 126289], [1, 2, 74323], [2, 3, 30934], [3, 4, 30934]];
    var trace = {
      type: 'sankey', arrangement: 'snap',
      node: {
        label: nodes.map(function (n) { return n.name; }),
        color: nodes.map(function (n) { return n.c; }),
        pad: 14, thickness: 14, line: { width: 0 }
      },
      link: {
        source: links.map(function (l) { return l[0]; }),
        target: links.map(function (l) { return l[1]; }),
        value: links.map(function (l) { return l[2]; }),
        color: links.map(function (l) { return hexA(nodes[l[0]].c, 0.24); }),
        hovertemplate: '%{source.label} &rarr; %{target.label}<br>%{value} records<extra></extra>'
      },
      textfont: { family: 'DM Sans, system-ui, sans-serif', size: 12, color: '#14161A' }
    };
    plot($('#plotSankeyIedb'), [trace], baseLayout({ margin: { l: 6, r: 6, t: 8, b: 8 } }));
  }

  function buildRobustness() {
    var mc = (D.rob && D.rob.monte_carlo) || null;
    if (!mc || !mc.top20 || !mc.top20.length || !window.Plotly) return;
    var top = mc.top20.slice(0, 15);
    var rows = top.slice().reverse();
    var labels = rows.map(function (r) { return r.peptide + ' \u00b7 ' + r.gene; });
    // subtitle with the global numbers
    var sub = $('#robustSub');
    if (sub) {
      sub.textContent = mc.n_draws.toLocaleString('en-US') + ' Dirichlet draws around 45 / 35 / 20 \u00b7 ranking correlation with shipped order: median \u03c1 ' + fmt(mc.spearman_p50, 3) + ' (5th to 95th: ' + fmt(mc.spearman_p05, 3) + ' to ' + fmt(mc.spearman_p95, 3) + ')';
    }
    var freqTrace = {
      type: 'bar', orientation: 'h',
      x: rows.map(function (r) { return r.top20_freq * 100; }),
      y: labels,
      marker: { color: rows.map(function (r) { return r.top20_freq >= 0.995 ? C.blue : (r.top20_freq >= 0.9 ? '#7C9BFF' : C.amber); }) },
      text: rows.map(function (r) { return fmt(r.top20_freq * 100, 1) + '%'; }),
      textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.ink2 }, cliponaxis: false,
      hovertemplate: '<b>%{y}</b><br>in the top 20 in %{x:.1f}% of draws<extra></extra>'
    };
    plot($('#plotRobustFreq'), [freqTrace], baseLayout({
      margin: { l: 124, r: 42, t: 6, b: 34 }, bargap: 0.34,
      xaxis: axis({ title: { text: 'share of draws in the top 20 (%)', font: { size: 11, color: C.muted } }, range: [0, 114], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.4, color: C.ink2 }, fixedrange: true, showline: false })
    }));
    var rankTrace = {
      type: 'scatter', mode: 'markers',
      x: rows.map(function (r) { return r.rank_p50; }),
      y: labels,
      error_x: {
        type: 'data', symmetric: false, thickness: 1.4, width: 3, color: hexA(C.blue, 0.55),
        array: rows.map(function (r) { return Math.max(0, r.rank_p95 - r.rank_p50); }),
        arrayminus: rows.map(function (r) { return Math.max(0, r.rank_p50 - r.rank_p05); })
      },
      marker: { size: 8, color: C.blue, line: { color: '#fff', width: 1 } },
      customdata: rows.map(function (r) { return [r.rank_p05, r.rank_p95, r.epirank]; }),
      hovertemplate: '<b>%{y}</b><br>median rank %{x:.0f} (5th to 95th: %{customdata[0]} to %{customdata[1]})<br>EpiRank %{customdata[2]:.1f}<extra></extra>'
    };
    var maxP95 = 0;
    rows.forEach(function (r) { if (r.rank_p95 > maxP95) maxP95 = r.rank_p95; });
    plot($('#plotRobustRank'), [rankTrace], baseLayout({
      margin: { l: 124, r: 24, t: 6, b: 34 },
      xaxis: axis({ title: { text: 'rank among 420 payload peptides (1 = best)', font: { size: 11, color: C.muted } }, range: [0, Math.max(20, maxP95 + 3)], fixedrange: true }),
      yaxis: axis({ type: 'category', categoryorder: 'array', categoryarray: labels, showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.4, color: C.ink2 }, fixedrange: true, showline: false })
    }));
  }

  function buildLoo() {
    var loo = (D.rob && D.rob.leave_one_out) || null;
    if (!loo || !window.Plotly) return;
    var defs = [
      { k: 'presentation', n: 'without presentation', c: C.teal },
      { k: 'pTCR', n: 'without ESM-2 pTCR', c: C.amber },
      { k: 'promiscuity', n: 'without HLA promiscuity', c: C.violet }
    ];
    var rows = defs.filter(function (d) { return loo[d.k]; }).map(function (d) {
      return { n: d.n, v: loo[d.k].spearman_vs_full, ov: loo[d.k].top20_overlap, c: d.c };
    }).reverse();
    var trace = {
      type: 'bar', orientation: 'h',
      x: rows.map(function (r) { return r.v; }),
      y: rows.map(function (r) { return r.n; }),
      marker: { color: rows.map(function (r) { return r.v >= 0.9 ? C.teal : (r.v >= 0.6 ? C.blue : C.amber); }) },
      text: rows.map(function (r) { return '\u03c1 ' + fmt(r.v, 3) + ' \u00b7 ' + r.ov + '/20 kept'; }),
      textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 }, cliponaxis: false,
      hovertemplate: '<b>%{y}</b><br>Spearman with full ranking %{x:.3f}<extra></extra>'
    };
    plot($('#plotLoo'), [trace], baseLayout({
      margin: { l: 168, r: 150, t: 8, b: 34 }, bargap: 0.45,
      xaxis: axis({ title: { text: 'Spearman correlation with the full ranking', font: { size: 11, color: C.muted } }, range: [0, 1.55], fixedrange: true, tickvals: [0, 0.2, 0.4, 0.6, 0.8, 1.0] }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'DM Sans, sans-serif', size: 11.5, color: C.ink2 }, fixedrange: true, showline: false })
    }));
  }

  function renderControls() {
    var v = D.epi.validation || {};
    var ci = v.auroc_ci95 || null;
    var perm = num(v.auroc_label_permutation);
    var el = $('#plotControls'); if (!el || !window.Plotly) return;
    var rows = [
      { n: 'Biophysics only (8 features)', v: v.auroc_biophysical_only, c: C.slate, err: null },
      { n: 'Shuffled-label control', v: perm === null ? 0.5 : perm, c: '#B9BFCB', err: null },
      { n: 'Blend, real labels (shipped)', v: v.auroc, c: C.blue, err: ci ? [v.auroc - ci[0], ci[1] - v.auroc] : null }
    ].reverse();
    var trace = {
      type: 'bar', orientation: 'h',
      x: rows.map(function (r) { return r.v; }),
      y: rows.map(function (r) { return r.n; }),
      marker: { color: rows.map(function (r) { return r.c; }) },
      error_x: {
        type: 'data', color: C.ink, thickness: 1.6, width: 6,
        array: rows.map(function (r) { return r.err ? r.err[1] : 0; }),
        arrayminus: rows.map(function (r) { return r.err ? r.err[0] : 0; })
      },
      text: rows.map(function (r) {
        if (r.err) return fmt(r.v, 4) + '  [' + fmt(v.auroc_ci95[0], 4) + ', ' + fmt(v.auroc_ci95[1], 4) + ']';
        return fmt(r.v, 4);
      }),
      textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink }, cliponaxis: false,
      hovertemplate: '<b>%{y}</b><br>AUROC %{x:.4f}<extra></extra>'
    };
    plot(el, [trace], baseLayout({
      margin: { l: 190, r: 26, t: 28, b: 34 }, bargap: 0.42,
      xaxis: axis({ title: { text: 'AUROC on the same held-out peptides', font: { size: 11, color: C.muted } }, range: [0.4, 0.87], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 }, fixedrange: true, showline: false }),
      shapes: [{ type: 'line', xref: 'x', yref: 'paper', x0: 0.5, x1: 0.5, y0: 0, y1: 1, line: { color: C.faint, width: 1.2, dash: 'dash' } }],
      annotations: [{ x: 0.5, y: 1.015, xref: 'x', yref: 'paper', yanchor: 'bottom', text: 'chance 0.50', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.muted } }]
    }));
  }

  function renderCompCorr() {
    var cc = D.rob && D.rob.component_corr;
    var el = $('#plotCompCorr'); if (!cc || !el || !window.Plotly) return;
    var short = cc.labels.map(function (l) { return l.replace('Presentation term', 'Presentation').replace('HLA promiscuity', 'Promiscuity').replace('ESM-2 pTCR', 'pTCR'); });
    var z = cc.matrix;
    var txt = z.map(function (row) { return row.map(function (v) { return v.toFixed(2); }); });
    var trace = {
      type: 'heatmap', z: z, x: short, y: short, text: txt, texttemplate: '%{text}',
      textfont: { family: 'IBM Plex Mono, monospace', size: 10.5, color: '#14161A' },
      colorscale: [[0, C.red], [0.35, '#F2B8B0'], [0.5, '#F5F4EF'], [0.65, '#B8C7FF'], [1, C.blue]],
      zmin: -1, zmax: 1, xgap: 3, ygap: 3, hoverongaps: false,
      colorbar: { title: { text: 'r', font: { size: 10, color: C.muted } }, thickness: 9, len: 0.7, tickfont: { family: 'IBM Plex Mono, monospace', size: 9, color: C.muted }, outlinewidth: 0 },
      hovertemplate: '%{y} vs %{x}<br>r = %{z:.3f}<extra></extra>'
    };
    plot(el, [trace], baseLayout({
      margin: { l: 96, r: 12, t: 8, b: 52 },
      xaxis: axis({ tickangle: 0, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.5, color: C.muted }, fixedrange: true, showgrid: false, side: 'bottom' }),
      yaxis: axis({ type: 'category', autorange: 'reversed', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.8, color: C.ink2 }, fixedrange: true, showline: false })
    }));
  }

  function buildMethods() {
    buildIedbSankey();
    buildRobustness();
    buildLoo();
    renderSankeySafety();
    renderSankeyLibrary();
    var rob = D.rob || {};
    var mc = rob.monte_carlo || null;
    var loo = rob.leave_one_out || {};
    var ans = $('#answerMethods');
    if (ans && mc) {
      var drops = Object.keys(loo).map(function (k) { return { k: k, s: loo[k].spearman_vs_full }; }).sort(function (a, b) { return a.s - b.s; })[0];
      var weakest = drops ? drops.k : 'n/a';
      ans.innerHTML = 'On Modal the shipped ranking survives its own sensitivity test: over <b>' + mc.n_draws.toLocaleString('en-US') + '</b> weight draws the order correlates with the shipped one at median \u03c1 <b>' + fmt(mc.spearman_p50, 3) + '</b> (5th to 95th: ' + fmt(mc.spearman_p05, 3) + ' to ' + fmt(mc.spearman_p95, 3) + '), and on average <b>' + fmt(mc.top20_overlap_mean, 1) + ' of 20</b> top peptides stay in the top 20. The ranking depends most on the ' + (weakest === 'pTCR' ? 'ESM-2 pTCR term' : (weakest === 'presentation' ? 'presentation term' : weakest)) + ' (dropping it gives \u03c1 ' + fmt(drops.s, 3) + '). None of this is a wet-lab validation.';
    }
  }

  // ------------------------------------------------------------------ live scorer
  function buildPrecomputed() {
    PRE = {};
    ['peptides', 'sstr2_peptides'].forEach(function (k) {
      (D.epi[k] || []).forEach(function (rec) {
        if (!rec.peptide) return;
        if (!PRE[rec.peptide] || rec.epirank > PRE[rec.peptide].epirank) PRE[rec.peptide] = rec;
      });
    });
  }
  function anchorFit(seq, allele) {
    var anchors = D.epi.allele_anchors || {};
    var alleles = anchors.alleles || {};
    var block = alleles[allele] || alleles.pooled;
    if (!block) return 0.5;
    var p2 = block.p2 || {}, pC = block.pC || {};
    function maxv(o) { var m = 0; Object.keys(o).forEach(function (k) { if (o[k] > m) m = o[k]; }); return m || 1; }
    var m2 = maxv(p2), mC = maxv(pC);
    var v2 = Math.min(1, (p2[seq[1]] || 0) / (m2 || 1));
    var vC = Math.min(1, (pC[seq[seq.length - 1]] || 0) / (mC || 1));
    return Math.round((0.55 * v2 + 0.45 * vC) * 1000) / 1000;
  }
  function tcrBiophys(seq) {
    var core = seq.length >= 8 ? seq.slice(3, -1) : seq;
    if (!core) core = seq;
    var hydro = 0, arom = 0;
    for (var i = 0; i < core.length; i++) { hydro += KD[core[i]] || 0; if ('FWY'.indexOf(core[i]) >= 0) arom++; }
    hydro = hydro / Math.max(core.length, 1); arom = arom / Math.max(core.length, 1);
    return Math.round(Math.min(1, Math.max(0.05, 0.42 + 0.08 * hydro + 0.65 * arom)) * 1000) / 1000;
  }
  function localScore(seq, allele) {
    var rec = PRE[seq];
    var anchor = anchorFit(seq, allele);
    var tcr = tcrBiophys(seq);
    if (rec) {
      var hla = D.epi.meta.hla_panel;
      var idx = hla.indexOf(allele);
      var aff = (idx >= 0 && rec.affinities_nm) ? rec.affinities_nm[idx] : null;
      var pres = (idx >= 0 && rec.presentation_percentile) ? rec.presentation_percentile[idx] : null;
      return {
        j: {
          sequence: seq, length: seq.length, allele: allele, method: 'precomputed_mhcflurry_esm2',
          matched_gene: rec.gene, matched_position: rec.start + '-' + rec.end, matched_domain: rec.domain,
          anchor_fit: anchor, tcr_immunogenicity_prob: rec.p_tcr, epirank_score: rec.epirank,
          precomputed_best_allele: rec.best_allele, best_affinity_nm: rec.best_affinity_nm,
          best_presentation_percentile: rec.best_presentation_percentile,
          affinity_nm_selected_allele: aff, presentation_percentile_selected_allele: pres,
          hla_promiscuity_fraction: rec.hla_promiscuity_fraction, mouse_identity_pct: rec.mouse_identity_pct,
          note: 'Exact precomputed MHCflurry 2.1.2 + ESM-2 entry.'
        },
        rec: rec
      };
    }
    var v = Math.round(100 * (0.55 * anchor + 0.45 * tcr) * 10) / 10;
    return {
      j: {
        sequence: seq, length: seq.length, allele: allele, method: 'anchor_pwm_biophysical_fallback',
        anchor_fit: anchor, tcr_immunogenicity_prob: tcr, epirank_score: v,
        note: 'Not in the precomputed library: scored with the allele anchor frequency model plus TCR-contact biophysics.'
      }, rec: null
    };
  }

  function ringSvg(v) {
    var r = 74, c = 2 * Math.PI * r;
    var off = c * (1 - clamp(v, 0, 100) / 100);
    var col = v >= 70 ? C.teal : (v >= 50 ? C.blue : C.amber);
    return '<svg width="176" height="176" viewBox="0 0 176 176" role="img" aria-label="NET-EpiRank ' + fmt(v, 1) + ' out of 100">' +
      '<circle cx="88" cy="88" r="' + r + '" fill="none" stroke="rgba(20,22,26,0.08)" stroke-width="12"/>' +
      '<circle cx="88" cy="88" r="' + r + '" fill="none" stroke="' + col + '" stroke-width="12" stroke-linecap="round" stroke-dasharray="' + c.toFixed(1) + '" stroke-dashoffset="' + off.toFixed(1) + '" transform="rotate(-90 88 88)" style="transition: stroke-dashoffset .8s cubic-bezier(.2,.7,.2,1)"/>' +
      '</svg>' +
      '<div class="ring-txt"><b>' + fmt(v, 1) + '</b><span>NET-EpiRank</span></div>';
  }

  function renderScoreResult(j, rec) {
    var out = $('#scoreOut'); if (!out) return;
    var badges = ['<span class="badge ' + (rec ? 'badge-clean' : 'badge-caution') + '">' + (rec ? 'Exact library entry' : 'Fallback model') + '</span>'];
    if (j.matched_gene) badges.push('<span class="badge badge-role">' + esc(j.matched_gene) + ' ' + esc(j.matched_position) + '</span>');
    if (j.allele) badges.push('<span class="badge badge-tmintra">' + esc(j.allele) + '</span>');
    if (j.mouse_identity_pct !== null && j.mouse_identity_pct !== undefined) badges.push('<span class="badge ' + (j.mouse_identity_pct >= 100 ? 'badge-clean' : 'badge-caution') + '">mouse ' + fmt(j.mouse_identity_pct, 0) + '%</span>');

    var partsHtml = '';
    if (rec) {
      var presTerm = 1 - clamp((rec.best_presentation_percentile || 0) / 2, 0, 1);
      var pt = 45 * presTerm, tt = 35 * (rec.p_tcr || 0), prt = 20 * (rec.hla_promiscuity_fraction || 0);
      partsHtml =
        '<div class="sp-bars">' +
        '<div class="sp-row"><span class="bl">Presentation 45%</span><span class="bar-track"><span class="bar-fill" style="width:' + clamp(presTerm * 100, 0, 100).toFixed(1) + '%;background:' + C.teal + '"></span></span><span class="bv">+' + fmt(pt, 1) + '</span></div>' +
        '<div class="sp-row"><span class="bl">ESM-2 pTCR 35%</span><span class="bar-track"><span class="bar-fill" style="width:' + clamp((rec.p_tcr || 0) * 100, 0, 100).toFixed(1) + '%;background:' + C.amber + '"></span></span><span class="bv">+' + fmt(tt, 1) + '</span></div>' +
        '<div class="sp-row"><span class="bl">Promiscuity 20%</span><span class="bar-track"><span class="bar-fill" style="width:' + clamp((rec.hla_promiscuity_fraction || 0) * 100, 0, 100).toFixed(1) + '%;background:' + C.violet + '"></span></span><span class="bv">+' + fmt(prt, 1) + '</span></div>' +
        '</div>' +
        '<div class="sp-total"><span>Sum of contributions</span><b>&asymp; ' + fmt(pt + tt + prt, 1) + ' / 100</b></div>';
    } else {
      partsHtml =
        '<div class="sp-bars">' +
        '<div class="sp-row"><span class="bl">Anchor fit 55%</span><span class="bar-track"><span class="bar-fill" style="width:' + clamp((j.anchor_fit || 0) * 100, 0, 100).toFixed(1) + '%;background:' + C.blue + '"></span></span><span class="bv">' + fmt(j.anchor_fit, 2) + '</span></div>' +
        '<div class="sp-row"><span class="bl">TCR chemistry 45%</span><span class="bar-track"><span class="bar-fill" style="width:' + clamp((j.tcr_immunogenicity_prob || 0) * 100, 0, 100).toFixed(1) + '%;background:' + C.amber + '"></span></span><span class="bv">' + fmt(j.tcr_immunogenicity_prob, 2) + '</span></div>' +
        '</div><div class="sp-total"><span>Fallback score</span><b>' + fmt(j.epirank_score, 1) + ' / 100</b></div>';
    }

    out.innerHTML =
      '<div class="score-grid">' +
        '<div class="score-ring">' + ringSvg(num(j.epirank_score) || 0) + '</div>' +
        '<div class="score-panel"><div class="score-badges">' + badges.join('') + '</div>' +
          '<p class="sp-title">What makes up the score</p>' + partsHtml +
          '<p class="score-plain"><b>In plain words:</b> ' + esc(plainScorerText(j, rec)) + '</p>' +
          '<p class="score-note">' + esc(j.note || '') + '</p></div>' +
        '<div class="score-panel"><p class="sp-title">Binding across the 12 HLA types (IC50 nM)</p><div id="scoreAff"></div></div>' +
      '</div>';

    var affEl = $('#scoreAff');
    if (affEl && rec && rec.affinities_nm) {
      var hla = D.epi.meta.hla_panel;
      var vals = rec.affinities_nm;
      var colors = vals.map(function (v, i) { return hla[i] === j.allele ? '#14161A' : (v < 50 ? C.blue : (v < 500 ? '#9DB4FF' : '#D8DEE9')); });
      var trace = {
        type: 'bar', orientation: 'h',
        x: vals, y: hla.map(function (a) { return a.replace('HLA-', ''); }),
        marker: { color: colors },
        text: vals.map(function (v) { return v >= 1000 ? Math.round(v / 1000) + 'k' : Math.round(v); }),
        textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 8.6, color: C.ink2 }, cliponaxis: false,
        hovertemplate: '%{y} &middot; IC50 %{x} nM<extra></extra>'
      };
      plot(affEl, [trace], baseLayout({
        margin: { l: 64, r: 40, t: 2, b: 30 }, showlegend: false, bargap: 0.3,
        xaxis: axis({ type: 'log', range: [0, 5.2], tickvals: [1, 10, 100, 1000, 10000], ticktext: ['1', '10', '100', '1k', '10k'], title: { text: 'nM', font: { size: 10, color: C.muted } }, fixedrange: true }),
        yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.4, color: C.ink2 }, fixedrange: true, showline: false, autorange: 'reversed' })
      }), BOX_PLOT_CONFIG);
    } else if (affEl) {
      affEl.innerHTML = '<div class="score-empty">Affinity across all 12 HLA types is stored for library peptides. This sequence used the fallback model, so only the selected HLA is scored.</div>';
    }
  }

  function initScorer() {
    var hla = D.epi.meta.hla_panel;
    var sel = $('#scoreAllele');
    if (sel) sel.innerHTML = hla.map(function (a) { return '<option value="' + esc(a) + '"' + (a === 'HLA-A*02:01' ? ' selected' : '') + '>' + esc(a) + '</option>'; }).join('');
    var empty = $('#scoreOut');
    if (empty) empty.innerHTML = '<div class="score-empty">Type a sequence or pick a preset. Exact MHCflurry + ESM-2 values come back for any peptide already in the library; new sequences use the lighter fallback model.</div>';
    var form = $('#scoreForm');
    if (form) {
      form.addEventListener('submit', function (ev) {
        ev.preventDefault();
        if (state.scoreBusy) return;
        var seq = ($('#scoreSeq').value || '').toUpperCase().replace(/[^A-Z]/g, '');
        $('#scoreSeq').value = seq;
        var allele = $('#scoreAllele').value || 'HLA-A*02:01';
        if (seq.length < 8 || seq.length > 14) { toast('Enter 8 to 14 amino acids'); return; }
        for (var i = 0; i < seq.length; i++) if (AA20.indexOf(seq[i]) < 0) { toast('Use the 20 standard amino acids'); return; }
        var local = localScore(seq, allele);
        renderScoreResult(local.j, local.rec);
        if (!local.rec) {
          // try the live scoring function for non-library sequences, silently keep the local fallback on failure
          state.scoreBusy = true;
          fetch('api/score-peptide', {
            method: 'POST', headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ sequence: seq, allele: allele })
          }).then(function (r) { return r.ok ? r.json() : null; }).then(function (j) {
            if (j && j.sequence === seq && j.method && j.method !== 'anchor_pwm_biophysical_fallback') {
              renderScoreResult(j, null);
            }
          }).catch(function () { /* keep fallback */ }).then(function () { state.scoreBusy = false; });
        }
      });
    }
    $$('.preset').forEach(function (b) {
      b.addEventListener('click', function () {
        $('#scoreSeq').value = b.dataset.seq || '';
        if (b.dataset.allele && sel) sel.value = b.dataset.allele;
        $('#scoreForm').dispatchEvent(new Event('submit', { cancelable: true, bubbles: true }));
      });
    });
  }

  // ------------------------------------------------------------------ step 04 model
  function buildModel() {
    var v = D.epi.validation;
    var roc = v.roc || {}, pr = v.pr || {};
    // ROC
    plot($('#plotRoc'), [
      { type: 'scatter', mode: 'lines', x: roc.fpr, y: roc.tpr, line: { color: C.blue, width: 2.4 }, fill: 'tozeroy', fillcolor: 'rgba(46,91,255,0.10)', hovertemplate: 'FPR %{x:.3f}<br>TPR %{y:.3f}<extra></extra>' },
      { type: 'scatter', mode: 'lines', x: [0, 1], y: [0, 1], line: { color: C.faint, width: 1.2, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 50, r: 14, t: 16, b: 42 },
      xaxis: axis({ title: { text: 'false positive rate', font: { size: 11, color: C.muted } }, range: [0, 1], fixedrange: true }),
      yaxis: axis({ title: { text: 'true positive rate', font: { size: 11, color: C.muted } }, range: [0, 1.02], fixedrange: true }),
      annotations: [{ x: 0.98, y: 0.1, xref: 'paper', yref: 'paper', xanchor: 'right', text: 'AUROC ' + fmt(v.auroc, 4), showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 12, color: C.blueInk } }]
    }));
    // PR
    plot($('#plotPr'), [
      { type: 'scatter', mode: 'lines', x: pr.recall, y: pr.precision, line: { color: C.teal, width: 2.4 }, fill: 'tozeroy', fillcolor: 'rgba(15,157,140,0.10)', hovertemplate: 'recall %{x:.3f}<br>precision %{y:.3f}<extra></extra>' },
      { type: 'scatter', mode: 'lines', x: [0, 1], y: [0.3841, 0.3841], line: { color: C.faint, width: 1.2, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 50, r: 14, t: 16, b: 42 },
      xaxis: axis({ title: { text: 'recall', font: { size: 11, color: C.muted } }, range: [0, 1], fixedrange: true }),
      yaxis: axis({ title: { text: 'precision', font: { size: 11, color: C.muted } }, range: [0, 1.02], fixedrange: true }),
      annotations: [{ x: 0.98, y: 0.1, xref: 'paper', yref: 'paper', xanchor: 'right', text: 'AUPRC ' + fmt(v.auprc, 4), showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 12, color: C.tealInk } }]
    }));
    // Calibration
    var cal = v.calibration || [];
    plot($('#plotCalib'), [
      { type: 'scatter', mode: 'lines+markers', x: cal.map(function (c) { return c.mean_pred; }), y: cal.map(function (c) { return c.observed; }),
        line: { color: C.violet, width: 2 }, marker: { size: 8, color: C.violet, line: { color: '#fff', width: 1.2 } },
        customdata: cal.map(function (c) { return c.n; }), hovertemplate: 'predicted %{x:.2f}<br>observed %{y:.2f}<br>n %{customdata}<extra></extra>' },
      { type: 'scatter', mode: 'lines', x: [0, 1], y: [0, 1], line: { color: C.faint, width: 1.2, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 50, r: 14, t: 16, b: 42 },
      xaxis: axis({ title: { text: 'predicted probability', font: { size: 11, color: C.muted } }, range: [0, 1], fixedrange: true }),
      yaxis: axis({ title: { text: 'observed fraction positive', font: { size: 11, color: C.muted } }, range: [0, 1], fixedrange: true })
    }));
    // Folds
    var folds = v.fold_auroc || [];
    plot($('#plotFolds'), [
      { type: 'bar', x: folds.map(function (_, i) { return 'Fold ' + (i + 1); }), y: folds,
        marker: { color: folds.map(function (f) { return f >= 0.68 ? C.blue : C.amber; }) },
        text: folds.map(function (f) { return fmt(f, 3); }), textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 }, cliponaxis: false,
        hovertemplate: '%{x} &middot; AUROC %{y:.4f}<extra></extra>' },
      { type: 'scatter', mode: 'lines', x: [-0.5, 4.5], y: [v.auroc, v.auroc], line: { color: C.ink, width: 1.3, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 50, r: 14, t: 22, b: 36 }, bargap: 0.45,
      xaxis: axis({ type: 'category', fixedrange: true, showgrid: false }),
      yaxis: axis({ title: { text: 'AUROC', font: { size: 11, color: C.muted } }, range: [0.6, 0.745], fixedrange: true }),
      annotations: [{ x: -0.45, y: 0.731, xref: 'x', yref: 'y', xanchor: 'left', yanchor: 'bottom', text: 'out-of-fold ' + fmt(v.auroc, 4), showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink } }]
    }));
    // Parts
    var comp = v.auroc_components || {};
    var partRows = [
      { n: 'Biophysics only (8 features)', v: v.auroc_biophysical_only, c: C.slate },
      { n: 'MLP head', v: comp.mlp_768_192, c: C.sky },
      { n: 'LightGBM head', v: comp.lgbm_pca256_seq, c: C.blue },
      { n: 'Blend (shipped)', v: comp.blend, c: C.teal }
    ].reverse();
    plot($('#plotParts'), [{
      type: 'bar', orientation: 'h', x: partRows.map(function (r) { return r.v; }), y: partRows.map(function (r) { return r.n; }),
      marker: { color: partRows.map(function (r) { return r.c; }) },
      text: partRows.map(function (r) { return fmt(r.v, 3); }), textposition: 'outside', textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink }, cliponaxis: false,
      hovertemplate: '%{y} &middot; AUROC %{x:.4f}<extra></extra>'
    }], baseLayout({
      margin: { l: 180, r: 48, t: 8, b: 34 }, bargap: 0.4,
      xaxis: axis({ title: { text: 'AUROC on the same held-out peptides', font: { size: 11, color: C.muted } }, range: [0.5, 0.74], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 }, fixedrange: true, showline: false })
    }));
    // Weights donut
    plot($('#plotWeights'), [{
      type: 'pie', hole: 0.62, labels: ['Presentation', 'ESM-2 pTCR', 'HLA promiscuity'], values: [45, 35, 20],
      marker: { colors: [C.blue, C.amber, C.violet], line: { color: '#fff', width: 2 } },
      texttemplate: '%{value}%', textposition: 'inside', textfont: { family: 'IBM Plex Mono, monospace', size: 12, color: '#fff' },
      hovertemplate: '%{label}: %{value}%<extra></extra>', sort: false, direction: 'clockwise', rotation: -90,
      insidetextorientation: 'horizontal'
    }], baseLayout({
      margin: { l: 10, r: 10, t: 8, b: 8 }, showlegend: true,
      legend: { orientation: 'h', x: 0.5, xanchor: 'center', y: -0.02, font: { family: 'DM Sans, sans-serif', size: 11, color: C.ink2 } },
      annotations: [{ x: 0.5, y: 0.5, xref: 'paper', yref: 'paper', text: 'NET-EpiRank', showarrow: false, font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.muted } }]
    }));
    renderControls();
    renderCompCorr();
    renderSensitivity();
    var ans = $('#answerModel');
    if (ans) {
      var fa = folds.length ? Math.min.apply(null, folds) : null;
      var fb = folds.length ? Math.max.apply(null, folds) : null;
      var ci = v.auroc_ci95;
      var perm = num(v.auroc_label_permutation);
      ans.innerHTML = 'Out-of-fold <b>AUROC ' + fmt(v.auroc, 4) + '</b>' + (ci ? ' (95% bootstrap CI ' + fmt(ci[0], 4) + ' to ' + fmt(ci[1], 4) + ')' : '') + ' and <b>PR-AUC ' + fmt(v.auprc, 4) + '</b> across five folds (' + fmt(fa, 3) + ' to ' + fmt(fb, 3) + '). The ESM-2 embeddings add ' + fmt((comp.lgbm_pca256_seq || 0) - (v.auroc_biophysical_only || 0), 2) + ' AUROC over chemistry alone, the blend adds a little more' + (perm !== null ? ', and the same head trained on shuffled labels falls to <b>' + fmt(perm, 3) + '</b> (chance)' : '') + '.';
    }
  }

  // ================================================================== v4 enrichment charts
  function spearmanRanks(a, b) {
    function ranks(v) {
      var idx = v.map(function (_, i) { return i; }).sort(function (i, j) { return v[i] - v[j]; });
      var r = new Array(v.length); var i = 0;
      while (i < v.length) {
        var j = i;
        while (j + 1 < v.length && v[idx[j + 1]] === v[idx[i]]) j++;
        var avg = (i + j) / 2 + 1;
        for (var k = i; k <= j; k++) r[idx[k]] = avg;
        i = j + 1;
      }
      return r;
    }
    var ra = ranks(a), rb = ranks(b), n = ra.length, ma = 0, mb = 0, num = 0, da = 0, db = 0;
    for (var i = 0; i < n; i++) { ma += ra[i]; mb += rb[i]; }
    ma /= n; mb /= n;
    for (var j = 0; j < n; j++) { num += (ra[j] - ma) * (rb[j] - mb); da += (ra[j] - ma) * (ra[j] - ma); db += (rb[j] - mb) * (rb[j] - mb); }
    return num / Math.sqrt((da || 1) * (db || 1));
  }

  function radarSvg(items, maxV) {
    var n = items.length, cx = 180, cy = 138, RAD = 92;
    function pt(i, frac) {
      var a = -Math.PI / 2 + i * 2 * Math.PI / n;
      return [cx + Math.cos(a) * RAD * frac, cy + Math.sin(a) * RAD * frac];
    }
    var maxItem = items.reduce(function (a, b) { return (b.v || 0) > (a.v || 0) ? b : a; }, items[0]);
    var col = maxItem.v > 4.5 ? C.red : (maxItem.v > 2.5 ? C.amber : C.teal);
    var s = '<svg viewBox="0 0 360 272" class="radar" role="img" aria-label="Radar chart of vital organ expression">';
    [0.25, 0.5, 0.75, 1].forEach(function (fr) {
      var ps = []; for (var i = 0; i < n; i++) { var p = pt(i, fr); ps.push(p[0].toFixed(1) + ',' + p[1].toFixed(1)); }
      s += '<polygon points="' + ps.join(' ') + '" fill="none" stroke="rgba(20,22,26,' + (fr === 1 ? 0.3 : 0.1) + ')" stroke-width="1"/>';
    });
    for (var i2 = 0; i2 < n; i2++) { var q = pt(i2, 1); s += '<line x1="' + cx + '" y1="' + cy + '" x2="' + q[0].toFixed(1) + '" y2="' + q[1].toFixed(1) + '" stroke="rgba(20,22,26,0.12)" stroke-width="1"/>'; }
    var poly = [], labels = '';
    items.forEach(function (it, i) {
      var f = Math.max(0.02, Math.min(1, (it.v || 0) / maxV));
      var p = pt(i, f); poly.push(p[0].toFixed(1) + ',' + p[1].toFixed(1));
      var lp = pt(i, 1.22);
      var anchor = Math.abs(lp[0] - cx) < 8 ? 'middle' : (lp[0] > cx ? 'start' : 'end');
      labels += '<text x="' + lp[0].toFixed(1) + '" y="' + (lp[1] + (lp[1] < cy ? 2 : 8)).toFixed(1) + '" text-anchor="' + anchor + '" font-size="9.5" font-family="IBM Plex Mono, monospace" fill="' + C.muted + '">' + esc(it.label) + '</text>';
      s += '<circle cx="' + p[0].toFixed(1) + '" cy="' + p[1].toFixed(1) + '" r="2.6" fill="' + col + '"/>';
    });
    s += '<polygon points="' + poly.join(' ') + '" fill="' + hexA(col, 0.16) + '" stroke="' + col + '" stroke-width="1.8"/>';
    s += labels + '</svg>';
    return s;
  }

  // ---- step 01 extras
  function renderMetastasis() {
    var el = $('#plotMetastasis'); if (!el) return;
    var rows = [];
    D.sur.genes.forEach(function (g) {
      var a = (g.tumor || {}).PanNET_Primary, b = (g.tumor || {}).PanNET_Metastasis;
      if (!a || !b || num(a.median) === null || num(b.median) === null) return;
      rows.push({ sym: g.symbol, p: a.median, m: b.median, d: b.median - a.median });
    });
    if (!rows.length) { el.innerHTML = '<div class="scene-fallback">Primary vs metastasis medians are not present in this bundle.</div>'; return; }
    rows.sort(function (x, y) { return x.d - y.d; });
    var ys = rows.map(function (r) { return r.sym; });
    var lx = [], ly = [];
    rows.forEach(function (r) { lx.push(r.p, r.m, null); ly.push(r.sym, r.sym, null); });
    var traces = [
      { type: 'scatter', mode: 'lines', x: lx, y: ly, line: { color: 'rgba(20,22,26,0.24)', width: 1.5 }, hoverinfo: 'skip' },
      { type: 'scatter', mode: 'markers', x: rows.map(function (r) { return r.p; }), y: ys,
        marker: { size: 8, color: '#E2E8F0', line: { color: '#94A3B8', width: 1.2 } },
        hovertemplate: '%{y} &middot; primary %{x:.2f}<extra></extra>' },
      { type: 'scatter', mode: 'markers', x: rows.map(function (r) { return r.m; }), y: ys, customdata: rows.map(function (r) { return r.d; }),
        marker: { size: 10, color: rows.map(function (r) { return r.d > 0 ? C.red : C.teal; }), line: { color: '#fff', width: 1 }, opacity: 0.92 },
        hovertemplate: '%{y} &middot; metastasis %{x:.2f}<br>delta %{customdata:+.2f} log2<extra></extra>' }
    ];
    var layout = baseLayout({
      margin: { l: 74, r: 22, t: 30, b: 40 },
      xaxis: axis({ title: { text: 'median log2 expression', font: { size: 11, color: C.muted } }, fixedrange: true, zeroline: false }),
      yaxis: axis({ type: 'category', showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 9.4, color: C.ink2 } }),
      annotations: [{ x: 0, y: 1.02, xref: 'paper', yref: 'paper', xanchor: 'left', yanchor: 'bottom', showarrow: false, text: 'grey = primary (n=83) \u00b7 coloured = metastasis (n=30) \u00b7 red = gained, teal = lost', font: { family: 'IBM Plex Mono, monospace', size: 9, color: C.muted } }]
    });
    plot(el, traces, layout);
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var q = ev.points && ev.points[0]; if (q && q.y) openGeneDrawer(q.y); });
  }

  function renderHpa() {
    var el = $('#hpaList'); if (!el || !D.hpa) return;
    var arr = D.sur.genes.slice().sort(function (a, b) { return ((b.tws || {}).PanNET || {}).score - ((a.tws || {}).PanNET || {}).score; });
    var html = arr.map(function (g) {
      var h = D.hpa[g.symbol] || {};
      var flag = ((g.tws || {}).PanNET || {}).risk_flag || g.risk_flag || 'UNKNOWN';
      var shortLbl = { CLEAN_VITAL_WINDOW: 'Clean', MODERATE_CAUTION: 'Caution', HIGH_OFF_TUMOR_RISK: 'High risk', UNKNOWN: 'n/a' };
      var spec = h.protein_tissue_specificity || 'n/a';
      var dist = h.protein_tissue_distribution || '';
      var clu = String(h.tissue_expression_cluster || '').replace(/^Cluster \d+: /, '');
      return '<div class="hpa-row">' +
        '<button type="button" class="hpa-gene" data-gene="' + esc(g.symbol) + '">' + esc(g.symbol) + '</button>' +
        '<span class="badge ' + (TIER_BADGE[flag] || 'badge-tmintra') + '">' + esc(shortLbl[flag] || flag) + '</span>' +
        '<span class="hpa-spec">' + esc(spec) + (dist && dist !== spec ? ' &middot; ' + esc(dist) : '') + '</span>' +
        '<span class="hpa-clu" title="' + esc(h.tissue_expression_cluster || '') + '">' + esc(clu) + '</span>' +
      '</div>';
    }).join('');
    el.innerHTML = '<div class="hpa-head"><span>gene</span><span>RNA call</span><span>HPA protein evidence</span><span>expression cluster</span></div>' + html;
    $$('#hpaList .hpa-gene').forEach(function (b) { b.addEventListener('click', function () { openGeneDrawer(b.dataset.gene); }); });
  }

  var PG = { w1: 60, w2: 30, w3: 10 };
  function pgScores() {
    var tot = PG.w1 + PG.w2 + PG.w3; if (!tot) tot = 1;
    var a = PG.w1 / tot, b = PG.w2 / tot, c = PG.w3 / tot;
    var rows = D.sur.genes.map(function (g) {
      var tw = (g.tws || {})[state.cohort] || {};
      return { sym: g.symbol, s: 100 * (a * (tw.window_norm || 0) + b * (tw.pct_positive_norm || 0) + c * (tw.has_ectodomain ? 1 : 0)), flag: tw.risk_flag || g.risk_flag || 'UNKNOWN', shipped: tw.score || 0 };
    });
    rows.sort(function (x, y) { return y.s - x.s; });
    return { rows: rows, w: [a, b, c] };
  }
  function renderPlayground() {
    var el = $('#plotPlayground'); if (!el) return;
    var res = pgScores();
    var top = res.rows.slice(0, 14);
    var trace = {
      type: 'bar', orientation: 'h',
      x: top.map(function (r) { return r.s; }).reverse(), y: top.map(function (r) { return r.sym; }).reverse(),
      marker: { color: top.map(function (r) { return TIER_COLOR[r.flag] || '#94A3B8'; }).reverse() },
      text: top.map(function (r) { return fmt(r.s, 1); }).reverse(), textposition: 'outside', cliponaxis: false,
      textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink },
      customdata: top.map(function (r) { return r.shipped; }).reverse(),
      hovertemplate: '<b>%{y}</b><br>re-weighted %{x:.1f} &middot; shipped %{customdata:.1f}<extra></extra>'
    };
    plot(el, [trace], baseLayout({
      margin: { l: 68, r: 48, t: 8, b: 34 }, bargap: 0.36,
      xaxis: axis({ title: { text: 're-weighted Therapeutic Window Score (0 to 100)', font: { size: 11, color: C.muted } }, range: [0, 112], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 } })
    }));
    var rho = spearmanRanks(res.rows.map(function (r) { return r.s; }), res.rows.map(function (r) { return r.shipped; }));
    var note = $('#pgNote'); if (note) note.textContent = 'rank correlation with shipped order: rho ' + rho.toFixed(2) + (Math.abs(rho - 1) < 0.001 ? ' (same order as shipped)' : '');
    var lab = $('#pgWeights'); if (lab) lab.textContent = 'weights ' + Math.round(res.w[0] * 100) + ' / ' + Math.round(res.w[1] * 100) + ' / ' + Math.round(res.w[2] * 100);
    var coh = $('#pgCohort'); if (coh) coh.textContent = COHORT_LABEL[state.cohort] || state.cohort;
  }
  function initPlayground() {
    ['1', '2', '3'].forEach(function (i) {
      var inp = $('#pgW' + i), out = $('#pgW' + i + 'o');
      if (!inp) return;
      inp.addEventListener('input', function () {
        PG['w' + i] = Number(inp.value) || 0;
        if (out) out.textContent = inp.value;
        renderPlayground();
      });
    });
    renderPlayground();
  }

  // ---- step 02 NK synapse
  var NK_COHORT_COLOR = { PanNET: C.blue, siNET: C.teal, rNET: C.amber };
  function renderNKPanel() {
    var el = $('#plotNKPanel'); if (!el || !D.nk) return;
    var order = ['PVR', 'NECTIN2', 'ULBP1', 'MICA', 'MICB', 'CD47', 'TGFB1', 'HLA-E', 'IL15'];
    var cohorts = ['PanNET', 'siNET', 'rNET'];
    var traces = cohorts.map(function (c) {
      var cs = (D.nk.nk_panel || {})[c] || { genes: {}, n: 0 };
      return {
        type: 'scatter', mode: 'markers', name: c + ' (n=' + cs.n + ')',
        x: order.map(function (g) { return ((cs.genes || {})[g] || {}).pct_positive || 0; }),
        y: order,
        customdata: order.map(function (g) { var r = ((cs.genes || {})[g] || {}); return [fmt(r.median, 2), r.role || '']; }),
        marker: { size: 11, color: NK_COHORT_COLOR[c], opacity: 0.88, line: { color: '#fff', width: 1.1 } },
        hovertemplate: '<b>%{y}</b> &middot; ' + c + '<br>positive %{x:.1f}% &middot; median %{customdata[0]} log2<br>%{customdata[1]}<extra></extra>'
      };
    });
    plot(el, traces, baseLayout({
      margin: { l: 78, r: 18, t: 42, b: 44 }, showlegend: true,
      legend: { orientation: 'h', x: 0, xanchor: 'left', y: 1.18, font: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink2 } },
      xaxis: axis({ title: { text: 'percent of tumours positive (log2 > 3)', font: { size: 11, color: C.muted } }, range: [-2, 104], fixedrange: true }),
      yaxis: axis({ type: 'category', categoryorder: 'array', categoryarray: order.slice().reverse(), showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 } })
    }));
  }

  function renderNKBalance() {
    var el = $('#plotNKBalance'); if (!el || !D.nk) return;
    var S = D.nk.samples || [];
    var av = S.map(function (s) { return s.a; }), iv = S.map(function (s) { return s.i; });
    var lo = Math.min.apply(null, av.concat(iv)) - 0.25, hi = Math.max.apply(null, av.concat(iv)) + 0.25;
    var cohorts = ['PanNET', 'siNET', 'rNET'];
    var traces = cohorts.map(function (c) {
      var sub = S.filter(function (s) { return s.c === c; });
      return {
        type: 'scatter', mode: 'markers', name: c + ' (' + sub.length + ')',
        x: sub.map(function (s) { return s.a; }), y: sub.map(function (s) { return s.i; }),
        customdata: sub.map(function (s) { return [s.s, s.b]; }),
        marker: { size: 8, color: NK_COHORT_COLOR[c], opacity: 0.78, line: { color: '#fff', width: 0.8 } },
        hovertemplate: '<b>' + c + '</b> &middot; %{customdata[0]}<br>activation %{x:.2f} &middot; brake %{y:.2f}<br>balance %{customdata[1]:.2f}<extra></extra>'
      };
    });
    traces.push({ type: 'scatter', mode: 'lines', x: [lo, hi], y: [lo, hi], line: { color: C.ink, width: 1.1, dash: 'dash' }, hoverinfo: 'skip', showlegend: false });
    plot(el, traces, baseLayout({
      margin: { l: 54, r: 18, t: 42, b: 46 }, showlegend: true,
      legend: { orientation: 'h', x: 0, xanchor: 'left', y: 1.18, font: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink2 } },
      xaxis: axis({ title: { text: 'activation ligands (mean log2)', font: { size: 11, color: C.muted } }, range: [lo, hi], fixedrange: true, zeroline: false }),
      yaxis: axis({ title: { text: 'brake ligands (mean log2)', font: { size: 11, color: C.muted } }, range: [lo, hi], fixedrange: true, zeroline: false }),
      annotations: [{ x: 0.98, y: 0.04, xref: 'paper', yref: 'paper', xanchor: 'right', showarrow: false, text: 'below the line = activation-leaning', font: { family: 'IBM Plex Mono, monospace', size: 8.8, color: C.tealInk } }]
    }));
  }

  function renderNKCoexpr() {
    var el = $('#plotNKCoexpr'); if (!el || !D.nk) return;
    var genes = D.nk.car_genes || [];
    var mode = state.nkMode || 'rho';
    var Z = mode === 'rho' ? D.nk.coexpr : D.nk.copos;
    var maxAbs = 0;
    if (mode === 'rho') Z.forEach(function (row, i) { row.forEach(function (v, j) { if (i !== j) maxAbs = Math.max(maxAbs, Math.abs(v)); }); });
    if (maxAbs < 0.05) maxAbs = 0.05;
    var trace = {
      type: 'heatmap', z: Z, x: genes, y: genes, xgap: 2, ygap: 2,
      colorscale: mode === 'rho' ? [[0, '#DC3B2E'], [0.5, '#F1EFE9'], [1, '#2E5BFF']] : [[0, '#F1EFE9'], [1, '#1F3FD6']],
      zmin: mode === 'rho' ? -maxAbs : 0, zmax: mode === 'rho' ? maxAbs : 1, zmid: mode === 'rho' ? 0 : null,
      colorbar: { thickness: 9, len: 0.72, tickfont: { family: 'IBM Plex Mono, monospace', size: 9, color: C.muted }, outlinewidth: 0, ticks: '' },
      hovertemplate: '%{y} vs %{x}<br>' + (mode === 'rho' ? 'rho %{z:.3f}' : 'co-positive %{z:.1%}') + '<extra></extra>'
    };
    if (mode !== 'rho') delete trace.zmid;
    plot(el, [trace], baseLayout({
      margin: { l: 72, r: 6, t: 10, b: 64 },
      xaxis: axis({ tickangle: -52, showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 8.8, color: C.ink2 } }),
      yaxis: axis({ autorange: 'reversed', showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 8.8, color: C.ink2 } })
    }));
    if (el.removeAllListeners) el.removeAllListeners('plotly_click');
    if (el.on) el.on('plotly_click', function (ev) { var q = ev.points && ev.points[0]; if (q && q.y) openGeneDrawer(q.y); });
  }

  function renderNKFit() {
    var el = $('#plotNKFit'); if (!el || !D.nk) return;
    var arr = (D.nk.corr_with_balance || []).slice().sort(function (a, b) { return a.rho - b.rho; });
    var lo = Math.min.apply(null, arr.map(function (d) { return d.rho; })), hi = Math.max.apply(null, arr.map(function (d) { return d.rho; }));
    plot(el, [{
      type: 'bar', orientation: 'h', x: arr.map(function (d) { return d.rho; }), y: arr.map(function (d) { return d.gene; }),
      marker: { color: arr.map(function (d) { return d.rho >= 0 ? C.blue : C.red; }) },
      text: arr.map(function (d) { return (d.rho >= 0 ? '+' : '') + d.rho.toFixed(2); }), textposition: 'outside', cliponaxis: false,
      textfont: { family: 'IBM Plex Mono, monospace', size: 9.4, color: C.ink },
      hovertemplate: '<b>%{y}</b><br>rho with NK balance %{x:+.3f}<extra></extra>'
    }], baseLayout({
      margin: { l: 62, r: 44, t: 8, b: 34 }, bargap: 0.34,
      xaxis: axis({ title: { text: 'Spearman rho with NK balance', font: { size: 11, color: C.muted } }, range: [lo - 0.06, hi + 0.12], fixedrange: true }),
      yaxis: axis({ type: 'category', showgrid: false, fixedrange: true, showline: false, tickfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 } })
    }));
  }

  function buildNK() {
    if (!D.nk) return;
    renderNKPanel(); renderNKBalance(); renderNKCoexpr(); renderNKFit();
    $$('#nkMatrixMode button').forEach(function (b) {
      b.addEventListener('click', function () {
        state.nkMode = b.dataset.m;
        $$('#nkMatrixMode button').forEach(function (x) { x.classList.toggle('is-on', x === b); });
        renderNKCoexpr();
        var sub = $('#nkCoSub');
        if (sub) sub.textContent = state.nkMode === 'copos' ? 'percent of the 212 tumours where both genes read above 3.0 (log2)' : 'Spearman rho of expression between the 16 CAR targets across 212 tumours';
      });
    });
    var fit = D.nk.fitness_by_cohort || {};
    var top = (D.nk.corr_with_balance || [])[0] || {};
    var ans = $('#answerNK');
    if (ans) {
      ans.innerHTML = 'Across <b>212</b> GSE98894 tumours the NK balance has a median of <b>' + fmt((fit.ALL || {}).median, 2) + '</b> log2 (activation minus brake): the brakes win on average, and the activation ligands actually measured here are <b>PVR</b> and <b>NECTIN2</b> (MICA, MICB and HLA-E read zero in this cohort). The CAR target most aligned with an activation-leaning NK environment is <b>' + esc(top.gene || 'n/a') + '</b> (rho ' + fmt(top.rho, 2) + '), a weak association by design, so read it as hypothesis-generating only.';
    }
  }

  // ---- sankeys (v4)
  function sankeyLayout(extra) {
    return baseLayout(Object.assign({ margin: { l: 8, r: 8, t: 8, b: 8 } }, extra || {}));
  }
  function renderVerdictSankey() {
    var el = $('#plotVerdictSankey'); if (!el) return;
    var genes = D.bri.genes || [];
    var car = genes.filter(function (g) { return g.role === 'CAR_Target'; });
    var refN = genes.length - car.length;
    var exp = car.filter(function (g) { return g.expressed_in_human_pannet && g.expressed_in_rip1tag2_tumor; });
    var notExp = car.length - exp.length;
    var cross = exp.filter(function (g) { return g.verdict === 'Cross-Reactive scFv Candidate'; }).length;
    var surr = exp.filter(function (g) { return g.verdict === 'Requires Murine Surrogate scFv'; }).length;
    var xeno = car.filter(function (g) { return String(g.verdict).indexOf('NSG') === 0; }).length;
    var N = ['28 panel genes', 'CAR-NK targets ' + car.length, 'Reference genes ' + refN, 'Expressed in both ' + exp.length, 'Not in human PanNET ' + notExp, 'Cross-reactive ' + cross, 'Mouse surrogate ' + surr, 'Xenograft only ' + xeno];
    var NC = [C.ink, C.blue, '#94A3B8', C.teal, C.violet, C.teal, C.amber, C.violet];
    var L = [[0, 1, car.length, 'rgba(46,91,255,0.28)'], [0, 2, refN, 'rgba(148,163,184,0.30)'], [1, 3, exp.length, 'rgba(15,157,140,0.28)'], [1, 4, notExp, 'rgba(109,74,255,0.28)'], [3, 5, cross, 'rgba(15,157,140,0.34)'], [3, 6, surr, 'rgba(225,144,0,0.34)'], [4, 7, xeno, 'rgba(109,74,255,0.34)']];
    plot(el, [{
      type: 'sankey', arrangement: 'snap',
      node: { label: N, color: NC, x: [0.02, 0.25, 0.25, 0.52, 0.52, 0.80, 0.80, 0.80], y: [0.50, 0.30, 0.80, 0.22, 0.55, 0.10, 0.36, 0.72], pad: 18, thickness: 15, line: { width: 0 }, font: { family: 'DM Sans, sans-serif', size: 11.5, color: C.ink } },
      link: { source: L.map(function (l) { return l[0]; }), target: L.map(function (l) { return l[1]; }), value: L.map(function (l) { return l[2]; }), color: L.map(function (l) { return l[3]; }) },
      hoverlabel: { bgcolor: '#14161A', font: { family: 'DM Sans, sans-serif', size: 12, color: '#fff' } }
    }], { font: { family: 'DM Sans, sans-serif', size: 11.5 }, margin: { l: 8, r: 8, t: 8, b: 8 }, paper_bgcolor: 'rgba(0,0,0,0)' }, PLOT_CONFIG);
  }
  function renderSankeySafety() {
    var el = $('#plotSankeySafety'); if (!el) return;
    var counts = { clean: 0, mod: 0, high: 0 };
    D.sur.genes.forEach(function (g) {
      var f = ((g.tws || {}).PanNET || {}).risk_flag || g.risk_flag;
      if (f === 'CLEAN_VITAL_WINDOW') counts.clean++; else if (f === 'MODERATE_CAUTION') counts.mod++; else if (f === 'HIGH_OFF_TUMOR_RISK') counts.high++;
    });
    var tot = counts.clean + counts.mod + counts.high;
    var N = ['28 panel genes', 'Clean window ' + counts.clean, 'Moderate caution ' + counts.mod, 'High off-tumour risk ' + counts.high];
    var NC = [C.ink, C.teal, C.amber, C.red];
    plot(el, [{
      type: 'sankey', arrangement: 'snap',
      node: { label: N, color: NC, x: [0.02, 0.62, 0.62, 0.62], y: [0.5, 0.15, 0.5, 0.85], pad: 20, thickness: 15, line: { width: 0 }, font: { family: 'DM Sans, sans-serif', size: 11.5, color: C.ink } },
      link: { source: [0, 0, 0], target: [1, 2, 3], value: [counts.clean, counts.mod, counts.high], color: ['rgba(15,157,140,0.32)', 'rgba(225,144,0,0.32)', 'rgba(220,59,46,0.30)'] }
    }], { font: { family: 'DM Sans, sans-serif', size: 11.5 }, margin: { l: 8, r: 8, t: 8, b: 8 }, paper_bgcolor: 'rgba(0,0,0,0)' }, PLOT_CONFIG);
  }
  function renderSankeyLibrary() {
    var el = $('#plotSankeyLibrary'); if (!el) return;
    if (!D.tbl || !D.tbl.length_by_gene) { el.innerHTML = '<div class="scene-fallback">enrich_tables.json is not in this bundle.</div>'; return; }
    var by = D.tbl.length_by_gene;
    var genes = Object.keys(by);
    var lens = ['8', '9', '10', '11'];
    var n = genes.length;
    var N = [], NC = [], X = [], Y = [];
    genes.forEach(function (g, i) {
      var tot = lens.reduce(function (a, l) { return a + (by[g][l] || 0); }, 0);
      N.push(g + ' ' + tot.toLocaleString('en-US')); NC.push(GENE_COLOR[g] || C.slate);
      X.push(0.02); Y.push(0.08 + i * (0.84 / Math.max(1, n - 1)));
    });
    lens.forEach(function (l, j) {
      N.push(l + '-mers ' + (D.tbl.length_totals[l] || 0).toLocaleString('en-US')); NC.push(C.slate);
      X.push(0.50); Y.push(0.14 + j * 0.24);
    });
    N.push('16,134 windows scored'); NC.push(C.ink); X.push(0.88); Y.push(0.5);
    var src = [], tgt = [], val = [], col = [];
    genes.forEach(function (g, i) {
      lens.forEach(function (l, j) {
        var v = by[g][l] || 0; if (!v) return;
        src.push(i); tgt.push(n + j); val.push(v); col.push(hexA(GENE_COLOR[g] || C.slate, 0.26));
      });
    });
    lens.forEach(function (l, j) {
      src.push(n + j); tgt.push(n + lens.length); val.push(D.tbl.length_totals[l] || 0); col.push('rgba(100,116,139,0.22)');
    });
    plot(el, [{
      type: 'sankey', arrangement: 'snap',
      node: { label: N, color: NC, x: X, y: Y, pad: 14, thickness: 14, line: { width: 0 }, font: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink } },
      link: { source: src, target: tgt, value: val, color: col }
    }], { font: { family: 'DM Sans, sans-serif', size: 10.5 }, margin: { l: 8, r: 8, t: 8, b: 8 }, paper_bgcolor: 'rgba(0,0,0,0)' }, PLOT_CONFIG);
  }

  // ---- step 04 extras: population coverage + uniqueness
  function renderPopCov() {
    var el = $('#plotPopCov'); if (!el || !D.pcov) return;
    var pops = D.pcov.meta.populations || [];
    var sets = D.pcov.sets || {};
    function tr(set, name, col) {
      var s = sets[set] || { cov: {}, avg: {} };
      return {
        type: 'bar', name: name, x: pops.map(function (p) { return p; }), y: pops.map(function (p) { return s.cov[p]; }),
        marker: { color: col },
        text: pops.map(function (p) { return fmt(s.cov[p], 1) + '%'; }), textposition: 'outside', cliponaxis: false,
        textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink },
        customdata: pops.map(function (p) { return s.avg[p]; }),
        hovertemplate: '<b>%{x}</b> &middot; ' + name + '<br>coverage %{y:.1f}% &middot; avg hits %{customdata:.1f}<extra></extra>'
      };
    }
    plot(el, [tr('top20_all', 'Top 20 peptides', C.blue), tr('sstr2_top10', 'Top 10 SSTR2 peptides', C.teal)], baseLayout({
      margin: { l: 50, r: 16, t: 42, b: 40 }, barmode: 'group', bargap: 0.34, bargroupgap: 0.12, showlegend: true,
      legend: { orientation: 'h', x: 0, xanchor: 'left', y: 1.18, font: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink2 } },
      xaxis: axis({ type: 'category', showgrid: false, fixedrange: true }),
      yaxis: axis({ title: { text: 'population coverage (%)', font: { size: 11, color: C.muted } }, range: [0, 112], fixedrange: true })
    }));
  }
  function renderUniq() {
    var el = $('#plotUniq'); if (!el || !D.uniq || !D.uniq.map) return;
    var counts = {}; var max = 0, tot = 0, zero = 0;
    Object.keys(D.uniq.map).forEach(function (k) {
      var v = D.uniq.map[k][0]; counts[v] = (counts[v] || 0) + 1; tot++; if (v === 0) zero++; if (v > max) max = v;
    });
    var xs = [], ys = [];
    for (var i = 0; i <= max; i++) { xs.push(String(i)); ys.push(counts[i] || 0); }
    plot(el, [{
      type: 'bar', x: xs, y: ys,
      marker: { color: xs.map(function (x) { return x === '0' ? C.teal : C.amber; }) },
      text: ys.map(function (y) { return y.toLocaleString('en-US'); }), textposition: 'outside', cliponaxis: false,
      textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink },
      hovertemplate: '%{x} other human proteins<br>%{y} peptides<extra></extra>'
    }], baseLayout({
      margin: { l: 54, r: 16, t: 22, b: 46 }, bargap: 0.36,
      xaxis: axis({ type: 'category', showgrid: false, fixedrange: true, title: { text: 'other human proteins carrying the peptide core (count)', font: { size: 11, color: C.muted } } }),
      yaxis: axis({ title: { text: 'peptides', font: { size: 11, color: C.muted } }, fixedrange: true }),
      annotations: [{ x: 0.99, y: 0.98, xref: 'paper', yref: 'paper', xanchor: 'right', yanchor: 'top', showarrow: false, text: zero.toLocaleString('en-US') + ' of ' + tot.toLocaleString('en-US') + ' peptides (' + (100 * zero / Math.max(1, tot)).toFixed(1) + '%) have no other carrier', font: { family: 'IBM Plex Mono, monospace', size: 9, color: C.tealInk } }]
    }));
    var sub = $('#uniqSub');
    if (sub) sub.textContent = 'how many other human proteins carry each peptide core (central 9-mer) - ' + tot.toLocaleString('en-US') + ' peptides vs 20,429 reviewed human proteins';
  }

  // ---- conclusion extras
  function initQuiz() {
    var box = $('#quizBox'); if (!box) return;
    var v = D.epi.validation || {};
    var perm = num(v.auroc_label_permutation);
    var pcs = (D.pcov && D.pcov.sets && D.pcov.sets.top20_all) ? D.pcov.sets.top20_all.cov : null;
    var QUIZ = [
      { q: 'Which gene has the cleanest therapeutic window (top TWS) in PanNET?', opts: ['CDH17', 'SSTR2', 'DLL3', 'GPC2'], a: 0, why: 'CDH17 tops the PanNET ranking by TWS; only 5 of the 28 genes sit in the clean tier.' },
      { q: 'What does the 85% ectodomain identity line decide?', opts: ['Whether one binder can serve both mouse and human', 'Whether a gene is expressed in tumours', 'Whether a peptide binds HLA', 'Whether a gene is a NET marker'], a: 0, why: 'At or above 85% the same scFv is expected to recognise both orthologs; below it a mouse surrogate is needed.' },
      { q: 'Which population has the lowest predicted coverage from the top 20 peptides?', opts: ['Black', 'Europe', 'Asian', 'Hispanic'], a: 0, why: 'Black populations have the lowest coverage' + (pcs ? ' (' + pcs.Black + '%)' : '') + ', because the 12-allele panel is weighted toward common European alleles; Europe is the highest' + (pcs ? ' (' + pcs.Europe + '%)' : '') + '.' },
      { q: 'Why is a transmembrane helix a poor CAR-NK target?', opts: ['The membrane hides it from the scFv', 'It is never expressed', 'It is too small to bind', 'It has no codons'], a: 0, why: 'A scFv reaches only the ectodomain; residues inside the lipid bilayer are invisible to it, though they can still be presented as peptides on MHC class I.' },
      { q: 'What happened when the model was trained on shuffled labels?', opts: ['AUROC fell to about chance', 'AUROC stayed near 0.70', 'AUROC rose above 0.70', 'Training failed'], a: 0, why: 'On shuffled labels the same head falls to AUROC ' + (perm !== null ? fmt(perm, 3) : 'about 0.5') + ', confirming the real signal is sequence-driven.' }
    ];
    function render() {
      box.innerHTML = QUIZ.map(function (q, qi) {
        return '<div class="quiz-q" data-q="' + qi + '"><p class="quiz-text"><b>Q' + (qi + 1) + '.</b> ' + esc(q.q) + '</p><div class="quiz-opts">' +
          q.opts.map(function (o, oi) { return '<button type="button" class="quiz-opt" data-q="' + qi + '" data-o="' + oi + '">' + esc(o) + '</button>'; }).join('') +
          '</div><p class="quiz-why" hidden>' + esc(q.why) + '</p></div>';
      }).join('');
      $$('#quizBox .quiz-opt').forEach(function (b) {
        b.addEventListener('click', function () {
          var q = b.dataset.q;
          $$('#quizBox .quiz-opt[data-q="' + q + '"]').forEach(function (x) { x.classList.remove('is-sel', 'is-correct', 'is-wrong'); x.disabled = false; });
          b.classList.add('is-sel');
          var why = $('#quizBox .quiz-q[data-q="' + q + '"] .quiz-why'); if (why) why.hidden = true;
          var sc = $('#quizScore'); if (sc) sc.textContent = '';
        });
      });
    }
    render();
    var btn = $('#quizCheck');
    if (btn) btn.addEventListener('click', function () {
      var score = 0, answered = 0;
      QUIZ.forEach(function (q, qi) {
        var opts = $$('#quizBox .quiz-opt[data-q="' + qi + '"]');
        var picked = opts.filter(function (x) { return x.classList.contains('is-sel'); })[0];
        var why = $('#quizBox .quiz-q[data-q="' + qi + '"] .quiz-why'); if (why) why.hidden = false;
        opts.forEach(function (x, oi) {
          x.disabled = true;
          x.classList.remove('is-sel');
          if (oi === q.a) x.classList.add('is-correct');
          if (picked && oi === Number(picked.dataset.o) && oi !== q.a) x.classList.add('is-wrong');
        });
        if (picked) { answered++; if (Number(picked.dataset.o) === q.a) score++; }
      });
      var sc = $('#quizScore'); if (sc) sc.textContent = score + ' / ' + QUIZ.length + ' correct' + (answered < QUIZ.length ? ' (' + (QUIZ.length - answered) + ' unanswered)' : '');
    });
  }

  function csvCell(v) {
    if (v === null || v === undefined) return '';
    var s = String(v);
    return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }
  function dlCsv(name, header, rows) {
    var csv = [header.map(csvCell).join(',')].concat(rows.map(function (r) { return r.map(csvCell).join(','); })).join('\n');
    var blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); if (a.parentNode) a.parentNode.removeChild(a); }, 800);
  }
  function exportGenesCsv() {
    var rows = D.sur.genes.map(function (x) {
      var t = x.tumor || {};
      return [x.symbol, x.role, x.uniprot_human, x.has_ectodomain ? 1 : 0, x.ectodomain_len, (x.tws.PanNET || {}).score, (x.tws.PanNET || {}).risk_flag, (x.tws.siNET || {}).score, (x.tws.rNET || {}).score, (x.tws['GSE118014'] || {}).score,
        (t.PanNET || {}).median, (t.PanNET || {}).pct_positive, (t.PanNET_Primary || {}).median, (t.PanNET_Metastasis || {}).median, (x.gtex || {}).max_tier1, ((D.hpa || {})[x.symbol] || {}).protein_tissue_specificity];
    });
    dlCsv('net_immunoatlas_genes.csv', ['symbol', 'role', 'uniprot_human', 'has_ectodomain', 'ectodomain_len', 'tws_PanNET', 'risk_PanNET', 'tws_siNET', 'tws_rNET', 'tws_GSE118014', 'median_PanNET', 'pct_positive_PanNET', 'median_primary', 'median_metastasis', 'gtex_max_tier1', 'hpa_protein_specificity'], rows);
  }
  function initExports() {
    var g = $('#dlGenes');
    if (g) g.addEventListener('click', exportGenesCsv);
    var rc = $('#btnRankCsv');
    if (rc) rc.addEventListener('click', exportGenesCsv);
    var p = $('#dlPeptides');
    if (p) p.addEventListener('click', function () {
      var rows = [];
      ['peptides', 'sstr2_peptides'].forEach(function (k) {
        var arr = (D.epi[k] || []).slice().sort(function (a, b) { return b.epirank - a.epirank; });
        arr.slice(0, k === 'peptides' ? 150 : 80).forEach(function (r) {
          var u = D.uniq && D.uniq.map ? D.uniq.map[r.peptide] : null;
          var io = D.tbl && D.tbl.iedb_overlap_payload ? D.tbl.iedb_overlap_payload[r.peptide] : null;
          rows.push([k === 'peptides' ? 'payload' : 'sstr2', r.gene, r.start, r.end, r.peptide, r.length, r.domain, r.best_allele, r.best_affinity_nm, r.p_tcr, r.epirank, r.hla_promiscuity_fraction, r.mouse_identity_pct, u ? u[0] : '', io ? io[0] : '', io ? io[1] : '']);
        });
      });
      dlCsv('net_immunoatlas_peptides.csv', ['set', 'gene', 'start', 'end', 'peptide', 'length', 'domain', 'best_allele', 'best_affinity_nm', 'p_tcr', 'epirank', 'hla_promiscuity_fraction', 'mouse_identity_pct', 'proteome_other_proteins', 'iedb_pos', 'iedb_neg'], rows);
    });
    var s = $('#dlSankey');
    if (s) s.addEventListener('click', function () {
      var rows = [];
      var car = D.bri.genes.filter(function (x) { return x.role === 'CAR_Target'; });
      var exp = car.filter(function (x) { return x.expressed_in_human_pannet && x.expressed_in_rip1tag2_tumor; });
      rows.push(['verdict', 'CAR-NK targets', car.length]);
      rows.push(['verdict', 'Reference genes', D.bri.genes.length - car.length]);
      rows.push(['verdict', 'Expressed in both species', exp.length]);
      rows.push(['verdict', 'Not in human PanNET', car.length - exp.length]);
      rows.push(['verdict', 'Cross-reactive', exp.filter(function (x) { return x.verdict === 'Cross-Reactive scFv Candidate'; }).length]);
      rows.push(['verdict', 'Mouse surrogate', exp.filter(function (x) { return x.verdict === 'Requires Murine Surrogate scFv'; }).length]);
      rows.push(['verdict', 'Xenograft only', car.filter(function (x) { return String(x.verdict).indexOf('NSG') === 0; }).length]);
      var tiers = { CLEAN_VITAL_WINDOW: 0, MODERATE_CAUTION: 0, HIGH_OFF_TUMOR_RISK: 0 };
      D.sur.genes.forEach(function (x) { var f = (x.tws.PanNET || {}).risk_flag || x.risk_flag; if (tiers[f] !== undefined) tiers[f]++; });
      rows.push(['safety', 'CLEAN_VITAL_WINDOW', tiers.CLEAN_VITAL_WINDOW]); rows.push(['safety', 'MODERATE_CAUTION', tiers.MODERATE_CAUTION]); rows.push(['safety', 'HIGH_OFF_TUMOR_RISK', tiers.HIGH_OFF_TUMOR_RISK]);
      if (D.tbl && D.tbl.length_by_gene) Object.keys(D.tbl.length_by_gene).forEach(function (gene) { ['8', '9', '10', '11'].forEach(function (l) { rows.push(['library', gene + ' ' + l + '-mers', D.tbl.length_by_gene[gene][l] || 0]); }); });
      if (D.pcov && D.pcov.sets) Object.keys(D.pcov.sets).forEach(function (k) { (D.pcov.meta.populations || []).forEach(function (pop) { rows.push(['population_coverage_' + k, pop, D.pcov.sets[k].cov[pop]]); }); });
      dlCsv('net_immunoatlas_sankey_tables.csv', ['diagram', 'bucket', 'value'], rows);
    });
    var pr = $('#btnPrint');
    if (pr) pr.addEventListener('click', function () { window.print(); });
  }

  // ================================================================== v5 blueprint items: scorecard, peptide table, lenses
  function allPeptides() {
    if (!state._pepAll) state._pepAll = (D.epi.peptides || []).concat(D.epi.sstr2_peptides || []);
    return state._pepAll;
  }
  function peptideBySeq(seq) {
    var arr = allPeptides();
    for (var i = 0; i < arr.length; i++) if (arr[i].peptide === seq) return arr[i];
    return null;
  }

  function renderScorecard() {
    var tbl = $('#scorecardTable'); if (!tbl) return;
    var cohort = state.cohort;
    var key = state.scoreSort.key, dir = state.scoreSort.dir;
    var rows = D.sur.genes.map(function (g) {
      var tw = (g.tws || {})[cohort] || {};
      var tt = (g.tumor || {})[cohort] || {};
      var prim = ((g.tumor || {}).PanNET_Primary || {}).median;
      var met = ((g.tumor || {}).PanNET_Metastasis || {}).median;
      var mo = (g.gtex || {}).max_tier1_tissue || '';
      var bg = bridgeBySymbol(g.symbol);
      var dmeta = (num(met) !== null && num(prim) !== null) ? (met - prim) : null;
      var gut = gutStats(g);
      return {
        sym: g.symbol, role: ROLE_LABEL[g.role] || g.role, tws: num(tw.score), risk: tw.risk_flag || g.risk_flag || 'UNKNOWN',
        vital: num((g.gtex || {}).max_tier1), organ: TISSUE_SHORT[mo] || mo || 'n/a',
        gut: gut ? gut.v : null, gutOrg: gut ? (TISSUE_SHORT[gut.k] || gut.k) : 'n/a',
        median: num(tt.median), pct: num(tt.pct_positive), ecto: g.has_ectodomain ? (g.ectodomain_len || 0) : 0,
        verdict: bg ? (VERDICT_SHORT[bg.verdict] || bg.verdict) : 'n/a', meta: dmeta
      };
    });
    rows.sort(function (a, b) {
      var va = a[key], vb = b[key];
      if (typeof va === 'string' || typeof vb === 'string') {
        va = String(va === null || va === undefined ? '' : va); vb = String(vb === null || vb === undefined ? '' : vb);
        return (va < vb ? -1 : (va > vb ? 1 : 0)) * dir;
      }
      if (va === null || va === undefined) va = dir === -1 ? -Infinity : Infinity;
      if (vb === null || vb === undefined) vb = dir === -1 ? -Infinity : Infinity;
      if (va === vb) return a.sym < b.sym ? -1 : 1;
      return (va < vb ? -1 : 1) * dir;
    });
    var cols = [['sym', 'Gene'], ['role', 'Role'], ['tws', 'TWS'], ['risk', 'Risk'], ['vital', 'Vital max'], ['organ', 'Organ'], ['gut', 'Gut max'], ['median', 'Tumour'], ['pct', '% pos'], ['ecto', 'Ectodomain'], ['verdict', 'Bridge'], ['meta', 'Met delta']];
    var head = '<thead><tr>' + cols.map(function (c) {
      var active = c[0] === key;
      return '<th data-k="' + c[0] + '" tabindex="0"' + (active ? ' class="is-sorted" aria-sort="' + (dir === 1 ? 'ascending' : 'descending') + '"' : '') + '>' + esc(c[1]) + (active ? (dir === 1 ? ' &uarr;' : ' &darr;') : '') + '</th>';
    }).join('') + '</tr></thead>';
    var body = '<tbody>' + rows.map(function (r) {
      return '<tr data-gene="' + esc(r.sym) + '">' +
        '<td class="t-sym">' + esc(r.sym) + '</td><td>' + esc(r.role) + '</td>' +
        '<td class="t-num"><b>' + fmt(r.tws, 1) + '</b></td>' +
        '<td><span class="badge ' + (TIER_BADGE[r.risk] || 'badge-tmintra') + '">' + esc(TIER_SHORT[r.risk] || r.risk) + '</span></td>' +
        '<td class="t-num">' + fmt(r.vital, 2) + '</td><td>' + esc(r.organ) + '</td>' +
        '<td class="t-num">' + (r.gut === null ? 'n/a' : fmt(r.gut, 2) + ' ' + esc(r.gutOrg) + (r.gut > 5 ? ' <span class="badge badge-risk" title="gut caveat: normal gut above 5.0 log2">GI risk</span>' : '')) + '</td>' +
        '<td class="t-num">' + fmt(r.median, 2) + '</td><td class="t-num">' + pctTxt(r.pct, 0) + '</td>' +
        '<td class="t-num">' + (r.ecto ? r.ecto + ' aa' : 'none') + '</td><td>' + esc(r.verdict) + '</td>' +
        '<td class="t-num">' + (r.meta === null ? 'n/a' : (r.meta >= 0 ? '+' : '') + fmt(r.meta, 2)) + '</td></tr>';
    }).join('') + '</tbody>';
    tbl.innerHTML = head + body;
    $$('#scorecardTable th').forEach(function (th) {
      function sortNow() {
        var k = th.dataset.k;
        if (state.scoreSort.key === k) state.scoreSort.dir = -state.scoreSort.dir;
        else {
          state.scoreSort.key = k;
          state.scoreSort.dir = (k === 'sym' || k === 'role' || k === 'risk' || k === 'organ' || k === 'verdict') ? 1 : -1;
        }
        renderScorecard();
      }
      th.addEventListener('click', sortNow);
      th.addEventListener('keydown', function (ev) { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); sortNow(); } });
    });
    $$('#scorecardTable tbody tr').forEach(function (tr) { tr.addEventListener('click', function () { openGeneDrawer(tr.dataset.gene); }); });
    var sub = $('#scorecardSub');
    if (sub) sub.textContent = (COHORT_LABEL[cohort] || cohort) + ' cohort · click a column header to sort · click a row for the gene card';
  }

  function renderPepTable() {
    var tbl = $('#pepTable'); if (!tbl) return;
    var dom = state.pepDom, len = state.pepLen, al = state.pepAllele;
    var hla = D.epi.meta.hla_panel || [];
    var ai = al === 'any' ? -1 : hla.indexOf(al);
    var all = allPeptides();
    var match = all.filter(function (p) {
      if (dom !== 'all' && p.domain !== dom) return false;
      if (len !== 'all' && String(p.length) !== String(len)) return false;
      if (ai >= 0) { var a = (p.affinities_nm || [])[ai]; if (!(a && a < 500)) return false; }
      return true;
    });
    match.sort(function (a, b) { return b.epirank - a.epirank; });
    var rows = match.slice(0, 60);
    var head = '<thead><tr>' + ['Peptide', 'Gene', 'Position', 'Len', 'Domain', 'Best HLA', 'IC50 nM', 'EpiRank', 'pTCR', 'Mouse %'].map(function (h) { return '<th>' + h + '</th>'; }).join('') + '</tr></thead>';
    var body = '<tbody>' + rows.map(function (p) {
      var db = PEPTIDE_DOMAIN[p.domain] || ['', p.domain];
      return '<tr data-pep="' + esc(p.peptide) + '"><td class="t-sym">' + esc(p.peptide) + '</td><td>' + esc(p.gene) + '</td>' +
        '<td class="t-num">' + p.start + '-' + p.end + '</td><td class="t-num">' + p.length + '</td>' +
        '<td><span class="badge ' + db[0] + '">' + esc(db[1]) + '</span></td>' +
        '<td>' + esc(String(p.best_allele || '').replace('HLA-', '')) + '</td><td class="t-num">' + fmt(p.best_affinity_nm, 1) + '</td>' +
        '<td class="t-num"><b>' + fmt(p.epirank, 1) + '</b></td><td class="t-num">' + fmt(p.p_tcr, 2) + '</td>' +
        '<td class="t-num">' + (p.mouse_identity_pct === null || p.mouse_identity_pct === undefined ? 'n/a' : fmt(p.mouse_identity_pct, 0)) + '</td></tr>';
    }).join('') + '</tbody>';
    tbl.innerHTML = head + body;
    var sub = $('#pepTableSub');
    if (sub) sub.textContent = match.length.toLocaleString('en-US') + ' of ' + all.length.toLocaleString('en-US') + ' peptides match · showing top ' + Math.min(60, match.length) + ' by EpiRank';
    $$('#pepTable tbody tr').forEach(function (tr) {
      tr.addEventListener('click', function () { var p = peptideBySeq(tr.dataset.pep); if (p) openPeptideDrawer(p); });
    });
  }

  function initPepTable() {
    var sel = $('#pepAlleleSel');
    if (sel && !sel.dataset.filled) {
      (D.epi.meta.hla_panel || []).forEach(function (a) {
        var o = document.createElement('option'); o.value = a; o.textContent = a.replace('HLA-', ''); sel.appendChild(o);
      });
      sel.dataset.filled = '1';
      sel.addEventListener('change', function () { state.pepAllele = sel.value; renderPepTable(); });
    }
    $$('#pepDomSeg button').forEach(function (b) {
      b.addEventListener('click', function () {
        state.pepDom = b.dataset.dom;
        $$('#pepDomSeg button').forEach(function (x) { x.classList.toggle('is-on', x === b); });
        renderPepTable();
      });
    });
    var ls = $('#pepLenSel');
    if (ls) ls.addEventListener('change', function () { state.pepLen = ls.value; renderPepTable(); });
    renderPepTable();
  }

  // ================================================================== validation: fold-grouping sensitivity
  function renderSensitivity() {
    var el = $('#plotSensitivity'); if (!el) return;
    var S = (D.sens && D.sens.schemes) || null;
    if (!S) { var card = $('#cardSensitivity'); if (card) card.style.display = 'none'; return; }
    var a = S.central_5mer || {}, b = S.central_7mer || {};
    var keys = [['auroc_lgbm', 'LightGBM head', C.blue], ['auroc_mlp', 'MLP head', C.sky], ['auroc_blend', 'Blend', C.teal]];
    var traces = keys.map(function (k) {
      return {
        type: 'bar', name: k[1], x: ['Central 5-mer (shipped)', '7-mer key'],
        y: [a[k[0]], b[k[0]]], marker: { color: k[2] },
        text: [fmt(a[k[0]], 4), fmt(b[k[0]], 4)], textposition: 'outside', cliponaxis: false,
        textfont: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink },
        hovertemplate: '%{x} &middot; ' + k[1] + ' AUROC %{y:.4f}<extra></extra>'
      };
    });
    var delta = (D.sens && typeof D.sens.delta_blend === 'number') ? D.sens.delta_blend : null;
    plot(el, traces, baseLayout({
      margin: { l: 50, r: 16, t: 36, b: 40 }, barmode: 'group', bargap: 0.32, bargroupgap: 0.1, showlegend: true,
      legend: { orientation: 'h', x: 0, xanchor: 'left', y: 1.2, font: { family: 'DM Sans, sans-serif', size: 10.5, color: C.ink2 } },
      xaxis: axis({ type: 'category', showgrid: false, fixedrange: true }),
      yaxis: axis({ title: { text: 'out-of-fold AUROC', font: { size: 11, color: C.muted } }, range: [0.6, 0.76], fixedrange: true }),
      annotations: [{ x: 0.99, y: 1.2, xref: 'paper', yref: 'paper', xanchor: 'right', showarrow: false, text: delta === null ? '' : 'blend delta ' + (delta >= 0 ? '+' : '') + fmt(delta, 4), font: { family: 'IBM Plex Mono, monospace', size: 10, color: C.ink2 } }]
    }));
    var sub = $('#sensSub');
    if (sub && a.auroc_blend !== undefined && b.auroc_blend !== undefined) {
      sub.textContent = '5-mer blend AUROC ' + fmt(a.auroc_blend, 4) + ' vs 7-mer ' + fmt(b.auroc_blend, 4) + ' (delta ' + (delta >= 0 ? '+' : '') + fmt(delta, 4) + ') · n_train ' + fmtInt((D.sens.meta || {}).n_train);
    }
  }

  // ------------------------------------------------------------------ chrome
  function bindChrome() {
    // info toggles
    document.addEventListener('click', function (ev) {
      var ib = ev.target.closest ? ev.target.closest('.info-btn') : null;
      if (ib) {
        var id = ib.dataset.info; var panel = id ? document.getElementById(id) : null;
        if (panel) {
          var open = panel.hidden;
          panel.hidden = !open;
          ib.setAttribute('aria-expanded', open ? 'true' : 'false');
        }
      }
      var tm = ev.target.closest ? ev.target.closest('.term') : null;
      if (tm) { ev.preventDefault(); openGlossary(tm.dataset.term); }
    });
    // drawer
    var dc = $('#drawerClose'); if (dc) dc.addEventListener('click', closeDrawer);
    var bd = $('#backdrop'); if (bd) bd.addEventListener('click', closeDrawer);
    document.addEventListener('keydown', function (ev) { if (ev.key === 'Escape') closeDrawer(); });
    var gb = $('#glossaryBtn'); if (gb) gb.addEventListener('click', function () { openGlossary(''); });
    var cc = $('#citeCopy');
    if (cc) cc.addEventListener('click', function () {
      var txt = ($('#citeText') || {}).textContent || '';
      if (navigator.clipboard && txt) {
        navigator.clipboard.writeText(txt).then(function () { toast('Citation copied'); }, function () { toast('Copy failed; select the text manually'); });
      } else { toast('Copy not available in this browser'); }
    });
    // hero scorer shortcut
    $$('[data-goto-scorer]').forEach(function (a) {
      a.addEventListener('click', function (ev) {
        ev.preventDefault();
        var el = $('#cardScorer');
        if (el) {
          var top = el.getBoundingClientRect().top + window.scrollY - 80;
          window.scrollTo({ top: Math.max(0, top), behavior: 'smooth' });
          setTimeout(function () { var inp = $('#scoreSeq'); if (inp) inp.focus({ preventScroll: true }); }, 650);
        }
      });
    });
    // reveal
    var revs = $$('.reveal');
    if ('IntersectionObserver' in window && !(window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches)) {
      var io = new IntersectionObserver(function (entries) {
        entries.forEach(function (e) { if (e.isIntersecting) { e.target.classList.add('in'); io.unobserve(e.target); } });
      }, { threshold: 0.08, rootMargin: '0px 0px -6% 0px' });
      revs.forEach(function (el) { io.observe(el); });
    } else {
      revs.forEach(function (el) { el.classList.add('in'); });
    }
    // path nav + scroll spy
    var links = $$('#pathNav .step-link');
    var sections = links.map(function (a) { return document.querySelector(a.getAttribute('href')); });
    var fill = $('#pathFill');
    var ticking = false;
    function onScroll() {
      ticking = false;
      var y = window.scrollY || document.documentElement.scrollTop;
      var docH = document.documentElement.scrollHeight - window.innerHeight;
      if (fill) fill.style.width = (docH > 0 ? clamp(y / docH, 0, 1) * 100 : 0) + '%';
      var active = -1;
      for (var i = 0; i < sections.length; i++) {
        var s = sections[i]; if (!s) continue;
        var top = s.getBoundingClientRect().top + y;
        if (y + window.innerHeight * 0.32 >= top) active = i;
      }
      links.forEach(function (a, i) {
        a.classList.toggle('is-current', i === active);
        a.classList.toggle('is-done', i < active);
      });
    }
    window.addEventListener('scroll', function () { if (!ticking) { ticking = true; requestAnimationFrame(onScroll); } }, { passive: true });
    window.addEventListener('resize', onScroll);
    onScroll();
  }

  // ------------------------------------------------------------------ boot
  function boot() {
    var raw = window.__NET_ATLAS_DATA__;
    if (!raw || !raw.surfaceome_safety || !window.Plotly) {
      document.body.insertAdjacentHTML('beforeend', '<div style="padding:40px;font-family:monospace">Data bundle or Plotly failed to load. Serve this folder over http and reload.</div>');
      return;
    }
    D = {
      sur: raw.surfaceome_safety, bri: raw.riptag2_bridge, epi: raw.sstr2_epirank, rob: raw.analysis_robustness || null,
      nk: raw.nk_synapse || null, tbl: raw.enrich_tables || null, stx: raw.structure_extra || null,
      hpa: raw.hpa_protein || null, pcov: raw.population_coverage || null, uniq: raw.proteome_uniqueness || null,
      sens: raw.analysis_sensitivity || null
    };
    R = {};
    (D.epi.topology.residues || []).forEach(function (r) { R[r.pos] = r; });
    buildPrecomputed();
    bindChrome();
    buildHero();
    buildIntro();
    buildSafety();
    buildNK();
    buildBridge();
    buildVaccine();
    buildModel();
    buildMethods();
    initQuiz();
    initExports();
    var ac = $('#answerConclusion');
    if (ac) ac.innerHTML = 'Three computational answers: <b>CDH17</b> opens the cleanest window (5 of 28 genes stay clean); <b>7 of 16</b> CAR-NK targets can share a human and mouse binder, with SSTR2 loops ECL1 and ECL2 100% identical; <b>KANPPAVTF</b> (CDH17) and <b>GRSSCTINW</b> (SSTR2 ECL2) top the peptide ranking. Every one of these is a prediction to test at the bench, not a finding from it.';
    window.__atlas = {
      openGeneDrawer: openGeneDrawer, openBridgeDrawer: openBridgeDrawer,
      openPeptideDrawer: openPeptideDrawer, openResidueDrawer: openResidueDrawer,
      openGlossary: openGlossary, state: state
    };
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
  else boot();
})();
