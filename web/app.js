/* NET-ImmunoAtlas front-end
   Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87
   Light scientific atlas: surfaceome safety, RIP1-Tag2 bridge, NET-EpiRank. */
(function () {
  'use strict';

  // ------------------------------------------------------------------ palette
  var C = {
    cobalt: '#0066CC', cobaltDeep: '#0B4A8F', cobaltSoft: '#E6F0FB',
    emerald: '#0B7A68', emeraldSoft: '#E4F4EF',
    coral: '#E04F33', coralSoft: '#FDECE8',
    violet: '#6B3FA0', violetSoft: '#F0EAF8',
    amber: '#D97706', amberSoft: '#FDF3E2',
    teal: '#0E8A8A', tealSoft: '#E3F4F4',
    slate: '#64748B', ink: '#0F172A', ink2: '#1E293B', muted: '#475569', faint: '#64748B',
    line: '#E2E8F0', grid: '#EEF2F7'
  };
  var TIER_COLORS = {
    CLEAN_VITAL_WINDOW: C.emerald, MODERATE_CAUTION: C.amber, HIGH_OFF_TUMOR_RISK: C.coral, UNKNOWN: '#94A3B8'
  };
  var TIER_LABEL = {
    CLEAN_VITAL_WINDOW: 'Clean vital window', MODERATE_CAUTION: 'Moderate caution',
    HIGH_OFF_TUMOR_RISK: 'High off-tumour risk', UNKNOWN: 'Not scored'
  };
  var ROLE_LABEL = {
    CAR_Target: 'CAR target', NK_Ligand: 'NK ligand', NK_Checkpoint: 'NK checkpoint',
    TIME_Suppressor: 'TIME suppressor', Cytokine_Armoring: 'Cytokine armoring', NET_Marker: 'NET marker'
  };
  var ROLE_COLOR = {
    CAR_Target: C.cobalt, NK_Ligand: C.teal, NK_Checkpoint: C.violet,
    TIME_Suppressor: C.coral, Cytokine_Armoring: C.amber, NET_Marker: C.slate
  };
  var GENE_COLORS = ['#0066CC', '#0B7A68', '#E04F33', '#6B3FA0', '#D97706', '#0E8A8A', '#DB2777', '#4F46E5', '#0891B2', '#65A30D', '#B45309', '#7C3AED'];
  var TISSUE_SHORT = {
    Heart_Left_Ventricle: 'Heart LV', Heart_Atrial_Appendage: 'Heart AA', Lung: 'Lung', Liver: 'Liver',
    Kidney_Cortex: 'Kidney ctx', Brain_Cortex: 'Brain ctx', Brain_Cerebellum: 'Cerebellum',
    Whole_Blood: 'Whole blood', Artery_Aorta: 'Aorta', Pancreas: 'Pancreas',
    Small_Intestine_Terminal_Ileum: 'Ileum', Colon_Transverse: 'Colon', Stomach: 'Stomach',
    Pituitary: 'Pituitary', Adrenal_Gland: 'Adrenal', Skin_Sun_Exposed_Lower_leg: 'Skin'
  };
  var STAGE_SHORT = ['Normal islet', 'Hyperplastic', 'Angiogenic', 'Insulinoma', 'Met-like / liver met'];
  var STAGE_DESC = [
    'Quiescent islets, RIP1-Tag2 transgene',
    'Proliferative islets',
    'Angiogenic switch',
    'Palpable insulinoma',
    'Met-like primaries and liver metastases'
  ];
  var COHORT_LABEL = { PanNET: 'PanNET', siNET: 'siNET', rNET: 'rNET', GSE118014: 'GSE118014 PanNET' };
  var COHORT_TITLE = { PanNET: 'PanNET', siNET: 'siNET', rNET: 'rNET', GSE118014: 'GSE118014' };
  var PEPTIDE_DOMAIN_BADGE = {
    Strict_Extracellular: ['badge-strict', 'Strict ECD'],
    Juxtamembrane_Extended_ECD: ['badge-juxta', 'Juxtamembrane ±5'],
    Transmembrane_Intracellular: ['badge-tmintra', 'TM / intracellular']
  };
  var ALLELE_AA = 'ACDEFGHIKLMNPQRSTVWY';
  var KD = { I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7, S: -0.8, W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5, N: -3.5, K: -3.9, R: -4.5 };
  var PLOT_CONFIG = { displayModeBar: false, responsive: true, locale: 'en' };

  var state = {
    view: 'surfaceome', lens: null, dataSource: null,
    surfaceome: { cohort: 'PanNET', role: 'All', sortKey: 'tws', sortDir: -1, query: '' },
    bridge: { selected: [], domain: 1 },
    epirank: {
      gene: 'SSTR2', domain: 'All', length: 'All', allele: 'HLA-A*02:01', query: '',
      sortKey: 'epirank', sortDir: -1, page: 0, pageSize: 40
    },
    rendered: { surfaceome: false, bridge: false, epirank: false }
  };
  window.__atlas = state;
  var DATA = null;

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
  function pct(x, d) { var v = num(x); return v === null ? 'n/a' : v.toFixed(d === undefined ? 0 : d) + '%'; }
  function clamp(x, a, b) { return Math.max(a, Math.min(b, x)); }
  function ax(extra) {
    var base = {
      gridcolor: C.grid, zerolinecolor: C.line, linecolor: '#CBD5E1', ticks: 'outside',
      tickcolor: '#CBD5E1', tickfont: { size: 10.5, color: C.faint }, automargin: true
    };
    return Object.assign(base, extra || {});
  }
  function baseLayout(extra) {
    var base = {
      font: { family: '"Inter", "Segoe UI", system-ui, -apple-system, sans-serif', size: 12, color: '#334155' },
      paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
      margin: { l: 60, r: 22, t: 16, b: 46 },
      hoverlabel: { bgcolor: '#FFFFFF', bordercolor: '#CBD5E1', font: { color: C.ink, size: 12 } },
      legend: { orientation: 'h', yanchor: 'bottom', y: 1.02, x: 0, font: { size: 11.5 } },
      hovermode: 'closest'
    };
    return Object.assign(base, extra || {});
  }
  function toast(msg) {
    var t = $('#toast'); if (!t) return;
    t.textContent = msg; t.hidden = false;
    clearTimeout(toast._t); toast._t = setTimeout(function () { t.hidden = true; }, 2600);
  }
  function resizeCharts(rootSel) {
    $$((rootSel || '') + ' .chart').forEach(function (el) {
      if (el && el.data) { try { Plotly.Plots.resize(el); } catch (e) { /* noop */ } }
    });
  }

  // ------------------------------------------------------------------ data load
  function loadData() {
    if (window.__NET_ATLAS_DATA__) {
      DATA = window.__NET_ATLAS_DATA__;
      state.dataSource = 'bundle';
      return Promise.resolve(DATA);
    }
    var names = ['surfaceome_safety', 'riptag2_bridge', 'sstr2_epirank'];
    return Promise.all(names.map(function (n) {
      return fetch('data/' + n + '.json', { cache: 'no-store' }).then(function (r) {
        if (!r.ok) throw new Error('HTTP ' + r.status + ' for ' + n);
        return r.json();
      });
    })).then(function (arr) {
      DATA = { surfaceome_safety: arr[0], riptag2_bridge: arr[1], sstr2_epirank: arr[2] };
      state.dataSource = 'json';
      return DATA;
    });
  }

  // ================================================================== KPIs
  function renderKpis() {
    var s = DATA.surfaceome_safety, b = DATA.riptag2_bridge, e = DATA.sstr2_epirank;
    var cn = s.meta.cohort_n || {};
    var nHuman = (cn.GEP_NET_ALL_GSE98894 || 0) + (cn.GSE118014_PanNET || 0);
    var nMouse = 0; Object.keys(b.meta.stage_n || {}).forEach(function (k) { nMouse += b.meta.stage_n[k]; });
    var doms = b.sstr2.domains || [];
    var e1 = doms.filter(function (d) { return d.name === 'ECL1'; })[0];
    var e2 = doms.filter(function (d) { return d.name === 'ECL2'; })[0];
    var identTxt = (e1 && e2 && e1.identity_pct === 100 && e2.identity_pct === 100) ? '100.0%' : (fmt(e1 && e1.identity_pct, 1) + '% / ' + fmt(e2 && e2.identity_pct, 1) + '%');
    var cards = [
      { color: C.cobalt, term: 'gep-net', label: 'Human GEP-NET transcriptomes', value: nHuman, unit: '', sub: (cn.GEP_NET_ALL_GSE98894 || 0) + ' GSE98894 + ' + (cn.GSE118014_PanNET || 0) + ' GSE118014 PanNET' },
      { color: C.teal, term: 'rip1-tag2', label: 'RIP1-Tag2 samples', value: nMouse, unit: '', sub: '5 stages, GSE73514 mouse model' },
      { color: C.emerald, term: 'gtex', label: 'GTEx v10 tissues', value: cn.GTEx_v10_tissues, unit: '', sub: (cn.GTEx_tier1_vital || 9) + ' Tier-1 vital organs' },
      { color: C.violet, term: 'mhcflurry', label: 'Peptides scored', value: fmtInt(e.meta.n_peptides_total), unit: '', sub: '× 12 HLA supertypes, MHCflurry 2.1.2' },
      { color: C.amber, term: 'auroc', label: 'Model OOF AUROC', value: fmt(e.validation.auroc, 3), unit: '', sub: fmtInt(e.validation.meta.n_train) + ' IEDB peptides, GroupKFold' },
      { color: C.coral, term: 'identity', label: 'SSTR2 ECL1 + ECL2 identity', value: identTxt, unit: '', sub: 'human P30874 = mouse P30875' }
    ];
    $('#kpiRow').innerHTML = cards.map(function (c) {
      return '<div class="kpi" style="--kcolor:' + c.color + '">' +
        '<button class="kpi-q term" data-term="' + esc(c.term) + '" type="button" title="What does this number mean? Click for the glossary" aria-label="Glossary: ' + esc(c.label) + '">?</button>' +
        '<div class="kpi-label">' + esc(c.label) + '</div>' +
        '<div class="kpi-value">' + esc(c.value) + '<span class="kpi-unit">' + esc(c.unit) + '</span></div>' +
        '<div class="kpi-sub">' + esc(c.sub) + '</div></div>';
    }).join('');
    var sec = s.meta.generated_utc ? new Date(s.meta.generated_utc).toLocaleString('en-GB', { day: '2-digit', month: 'short', year: 'numeric', hour: '2-digit', minute: '2-digit' }) : '';
    $('#sourceText').textContent = 'Precomputed static artifacts loaded (' + (state.dataSource === 'bundle' ? 'offline bundle' : 'JSON files') + '), all views render without a login';
    $('#sourceStamp').textContent = sec ? 'Generated ' + sec + ' UTC' : '';
  }

  // ================================================================== EDUCATION
  var GLOSSARY = [
    { key: 'gep-net', term: 'GEP-NET', text: 'Gastro-enteropancreatic neuroendocrine tumour. A cancer of hormone-making neuroendocrine cells arising in the pancreas, small intestine, rectum or stomach. Usually slow-growing, but can spread to the liver.' },
    { key: 'pannet', term: 'PanNET', text: 'Pancreatic neuroendocrine tumour, the pancreatic subtype of GEP-NET. 113 samples in GSE98894 plus 33 in GSE118014 are used here.' },
    { key: 'sstr2', term: 'SSTR2', text: 'Somatostatin receptor type 2. A seven-transmembrane receptor on neuroendocrine cells, target of somatostatin analogues and DOTATATE PET imaging, and the main vaccine target in View 03.' },
    { key: 'surface-antigen', term: 'Surface protein (antigen)', text: 'A protein with a part exposed on the outside of the cell membrane, where an antibody, CAR or immune receptor can reach it. Only a minority of proteins are reachable this way.' },
    { key: 'car-nk', term: 'CAR-NK cell', text: 'A natural killer cell engineered to carry a chimeric antigen receptor: an extracellular recognition domain (usually an scFv) fused to signalling domains. It kills any cell that displays its target.' },
    { key: 'scfv', term: 'scFv', text: 'Single-chain variable fragment: the antigen-binding tip of an antibody, used as the targeting sensor of a CAR or bispecific. It recognises a small surface patch, roughly 5 to 15 amino acids.' },
    { key: 'on-target', term: 'On-target, off-tumour toxicity', text: 'Damage to healthy tissue caused by a therapy hitting its intended target where that target is also present. The central safety risk for CAR therapies, and the reason the therapeutic window matters.' },
    { key: 'ectodomain', term: 'Ectodomain', text: 'The part of a membrane protein that lies outside the cell. Antibodies and CARs can only touch the ectodomain; the transmembrane and intracellular parts are hidden.' },
    { key: 'ecl', term: 'ECL (extracellular loop)', text: 'Loops connecting transmembrane helices that face the outside of the cell. In SSTR2, ECL1 (residues 104 to 118) and ECL2 (182 to 207) are 100% identical between human and mouse.' },
    { key: 'tm', term: 'Transmembrane helix', text: 'A stretch of about 20 hydrophobic amino acids that crosses the cell membrane. SSTR2 has seven. The membrane interior is invisible to antibodies; only its outer surface can be bound.' },
    { key: 'juxtamembrane', term: 'Juxtamembrane region', text: 'The five amino acids on either side of a membrane boundary. Peptides from here can still be presented, because the proteasome cuts near the membrane edge.' },
    { key: 'tws', term: 'Therapeutic Window Score (TWS)', text: 'A 0 to 100 score built for this atlas: 100 x (0.60 x window + 0.30 x fraction of tumours positive + 0.10 x has ectodomain). The window is the tumour median minus a penalty for the highest and average expression in nine vital organs. High means more selective.' },
    { key: 'gtex', term: 'GTEx', text: 'Genotype-Tissue Expression project: a public atlas of RNA expression across normal human tissues. Version 10 provides median TPM for 68 tissues, used here as the normal-organ safety baseline.' },
    { key: 'log2', term: 'log2(TPM+1) and log2(CPM+1)', text: 'Log-transformed expression. TPM (transcripts per million) and CPM (counts per million) correct for sequencing depth; adding 1 avoids the log of zero; each unit is a doubling of RNA level.' },
    { key: 'tier1', term: 'Tier-1 vital organs', text: 'The nine normal tissues where on-target damage is dose-limiting or fatal: heart (left ventricle, atrial appendage), lung, liver, kidney cortex, brain cortex, brain cerebellum, whole blood and aorta.' },
    { key: 'pct-positive', term: '% positive tumours', text: 'Percentage of tumours in the cohort where the gene reads above 3.0 on the log2 scale. High positivity means most patients could qualify for the target.' },
    { key: 'rip1-tag2', term: 'RIP1-Tag2 (RT2) mouse', text: 'A transgenic mouse expressing the SV40 T antigen in pancreatic islet cells under the RIP1 promoter. It develops islet tumours in reproducible stages: normal islet, hyperplastic, angiogenic, insulinoma, then liver metastases.' },
    { key: 'angiogenic', term: 'Angiogenic switch', text: 'The stage when a small tumour starts recruiting new blood vessels to grow beyond a few millimetres. Stage 3 of the RIP1-Tag2 model.' },
    { key: 'identity', term: 'Sequence identity', text: 'The percentage of positions where two aligned protein sequences carry the same amino acid. Identity over the whole ectodomain hides local differences: the SSTR2 loops ECL1 and ECL2 are 100% identical even though the full ectodomain is 84%.' },
    { key: 'ortholog', term: 'Ortholog', text: 'The same gene in another species, inherited from a common ancestor. SSTR2 (human P30874) and Sstr2 (mouse P30875) are orthologs.' },
    { key: 'hla', term: 'HLA (human leukocyte antigen)', text: 'The human MHC proteins that present peptides on the cell surface. A patient carries six class-I HLA alleles; this atlas uses 12 common HLA supertypes to estimate population coverage.' },
    { key: 'mhc-class-i', term: 'MHC class I', text: 'The molecule that displays 8 to 11 amino acid peptides derived from proteins inside the cell to CD8 T cells. A peptide must bind MHC class I, survive processing and reach the surface to be seen.' },
    { key: 'peptide', term: 'Peptide (epitope)', text: 'The short amino acid sequence actually shown to a T cell. This atlas tests every 8-, 9-, 10- and 11-residue window from seven NET antigens.' },
    { key: 'tcr', term: 'TCR (T-cell receptor)', text: 'The receptor on a T cell that recognises a peptide sitting in an HLA molecule. Its contact surface reads the central residues P4 to P(L-1) of the peptide, while the ends are anchored in the HLA groove.' },
    { key: 'epitope', term: 'Epitope', text: 'The exact part of an antigen that a T cell or antibody recognises. For CD8 T cells it is the presented peptide; for a CAR it is the surface patch bound by the scFv.' },
    { key: 'ic50', term: 'IC50 (binding affinity, nM)', text: 'The peptide concentration giving half-maximal binding to an HLA molecule. Lower means tighter: under 50 nM strong, 50 to 500 nM weak or moderate, above 500 nM unlikely to be presented.' },
    { key: 'processing', term: 'Processing score', text: 'MHCflurry prediction of how well the peptide survives proteasomal cleavage and transport into the cell. A peptide that binds tightly but is never processed will not reach the surface.' },
    { key: 'presentation', term: 'Presentation percentile', text: 'How the peptide combined binding and processing score ranks against a reference peptide set. Lower is better: top 0.5% is elite presentation, and 2% is the cap used in the presentation term.' },
    { key: 'promiscuity', term: 'HLA promiscuity', text: 'The fraction of the 12 HLA supertypes that bind the peptide under 500 nM. A promiscuous peptide could cover patients with many different HLA types; a restrictive one only a few.' },
    { key: 'esm2', term: 'ESM-2', text: 'A protein language model pretrained on hundreds of millions of protein sequences to predict masked amino acids. Its internal embeddings capture sequence patterns that correlate with structure and immune recognition; 650M is the model size used here.' },
    { key: 'mhcflurry', term: 'MHCflurry 2.1.2', text: 'An open-source MHC class-I prediction tool. It predicts binding affinity (IC50), antigen processing and a combined presentation percentile for any peptide and HLA allele.' },
    { key: 'iedb', term: 'IEDB', text: 'Immune Epitope Database (NIH). A curated collection of experimentally tested immune epitopes. 126,289 human class-I T-cell assays were downloaded; 30,934 unique peptides had a consistent positive or negative label.' },
    { key: 'groupkfold', term: 'GroupKFold by central 5-mer', text: 'A cross-validation split that keeps peptides sharing the same central five amino acids in the same fold, so near-identical variants cannot inflate the score by appearing on both sides.' },
    { key: 'auroc', term: 'AUROC', text: 'Area under the receiver operating characteristic curve: the probability that the model ranks a true positive peptide above a true negative one. 0.5 is chance, 1.0 is perfect; 0.70 is useful triage.' },
    { key: 'auprc', term: 'AUPRC', text: 'Area under the precision-recall curve. With a positive rate of 38%, chance precision is 0.38; 0.61 means the top-ranked peptides are enriched for real T-cell hits.' },
    { key: 'calibration', term: 'Calibration', text: 'Whether predicted probabilities match observed frequencies. A point on the diagonal means that when the model says 0.7, about 70% of such peptides were truly positive.' },
    { key: 'epirank', term: 'NET-EpiRank', text: 'This atlas priority score, 0 to 100: 100 x (0.45 x presentation term + 0.35 x ESM-2 TCR probability + 0.20 x HLA promiscuity). High means a peptide likely to be presented, likely immunogenic and likely to cover many HLA types.' },
    { key: 'ptcr', term: 'ESM-2 pTCR', text: 'Probability (0 to 1) from the peptide-immunogenicity model that the peptide would trigger a human T-cell response, given its sequence alone. It is not an HLA-specific binding score.' },
    { key: 'bulge', term: 'TCR-facing bulge (P4 to P(L-1))', text: 'The central residues of the peptide that stick out of the HLA groove and are touched by the T-cell receptor. The model keeps a separate mean embedding of these residues.' },
    { key: 'anchor', term: 'Anchor residue (P2 and P9)', text: 'The amino acids at the second and last positions of a peptide that slot into pockets of the HLA molecule. Different HLA types prefer different anchors; the live fallback scorer uses training-data anchor frequencies.' }
  ];

  function openGlossary(key) {
    var items = GLOSSARY.map(function (g) {
      return '<div class="gl-term' + (g.key === key ? ' is-target' : '') + '" id="gl-' + g.key + '">' +
        '<div class="gl-term-name">' + esc(g.term) + '</div><p>' + esc(g.text) + '</p></div>';
    }).join('');
    openDrawer('Glossary <span class="sub">' + GLOSSARY.length + ' plain-language definitions. Click any dotted term in the atlas to jump here.</span>',
      '<div class="gl-note">Biology, statistics and data sources in one place. Nothing here is assumed knowledge.</div><div class="gl-list">' + items + '</div>');
    var el = key ? document.getElementById('gl-' + key) : null;
    if (el) setTimeout(function () { el.scrollIntoView({ block: 'center', behavior: 'smooth' }); }, 140);
    if (el) toast('Glossary: ' + (GLOSSARY.filter(function (g) { return g.key === key; })[0] || {}).term);
  }

  var TOUR = [
    { view: null, target: '#primer', title: 'The clinical problem in one minute',
      text: 'A NET is a slow-growing cancer of hormone-making cells. Two experimental treatments both depend on surface proteins: <b>CAR-NK cells</b> that bind a surface target directly, and <b>vaccines</b> that show T cells a short peptide. The atlas settles the three questions a lab must answer before testing either: is it safe, does it work in mice, and which peptide?' },
    { view: 'surfaceome', target: '#chartWindow', title: 'Reading the therapeutic window',
      text: 'Each bubble is one gene. Further left means less expression in vital organs. Higher up means more in the tumour. The pale green <b>top-left box</b> is the safe zone. The amber line at 2.5 and the red line at 4.5 mark where normal organs start reading the target. Move the cohort buttons (PanNET, siNET, rNET, GSE118014) to see how the window shifts.' },
    { view: 'surfaceome', target: '#chartHeatmap', title: 'Tumour against normal tissue',
      text: 'Each row is a gene, each column a tumour (first four, blue header) or a normal organ (the rest). A good target is dark under the tumour header and pale under vital organs. Compare CDH17 near the top (clean) with CD47, which is dark almost everywhere. Click any row for the numbers behind it.' },
    { view: 'bridge', target: '#chartTrajectory', title: 'The RIP1-Tag2 mouse in five stages',
      text: 'RIP1-Tag2 mice develop insulinomas in steps: normal islet, hyperplastic, angiogenic (new blood vessels, shaded), insulinoma, then liver metastases. Each line is one mouse gene. A line that climbs with stage is switched on by the time a therapy would be tested. Toggle the gene chips to compare targets.' },
    { view: 'bridge', target: '#chartQuadrant', title: 'One binder for two species?',
      text: 'x is how identical the human and mouse ectodomains are; y is how strongly the mouse gene reads in insulinomas. The dashed lines at <b>85% identity</b> and <b>5.0 expression</b> split the plot. Top-right: one cross-reactive binder can work in both species. Top-left: expressed in mouse, but build a mouse-specific binder. Below: xenograft-only target.' },
    { view: 'bridge', target: '#sstr2DomainPills', title: 'The SSTR2 loop discovery',
      text: 'SSTR2 has four extracellular domains. Across the whole ectodomain, human and mouse are 84.0% identical, just below the 85% rule. Individually, though, <b>ECL1 (15 of 15) and ECL2 (26 of 26) are 100% identical</b>. Click the pills: an antibody aimed at those loops should recognise both species, even though the N-terminus drifts.' },
    { view: 'epirank', target: '#chartResidueTrack', title: 'Where on SSTR2 are the hotspots?',
      text: 'The protein runs left to right from residue 1 to 369. Grey bands are transmembrane helices, blue bands are extracellular, teal are the membrane borders. The blue line is the best EpiRank of any peptide covering that residue; the violet dotted line is the best T-cell probability. Peaks inside blue bands are where a vaccine can reach a presented peptide.' },
    { view: 'epirank', target: '#chartHlaHeatmap', title: 'Binding is the first test',
      text: 'Each row is a peptide and each column an HLA type. The number in a cell is the predicted IC50 in nanomolar: <b>lower means tighter binding</b>. Deep blue is under 50 nM (strong), pale blue under 500 nM. A peptide that binds several HLA types could cover more patients.' },
    { view: 'epirank', target: '.scorer-card', title: 'Try it yourself',
      text: 'Type any 8 to 14 amino acids, choose an HLA and press <b>Score peptide</b>. Click the preset <b>ALVHWPFGK</b> (SSTR2 loop ECL1, 100% identical in mouse) for a worked example, then change the HLA and watch the binding number move. Remember: precomputed peptides show exact model values, new sequences use the simpler fallback.' }
  ];
  var tourIdx = -1;

  function renderTourDots() {
    var dots = $('#tourDots');
    if (!dots) return;
    dots.innerHTML = TOUR.map(function (_, i) {
      return '<span class="' + (i < tourIdx ? 'is-done' : (i === tourIdx ? 'is-now' : '')) + '"></span>';
    }).join('');
  }
  function startTour() { tourIdx = 0; $('#tourBar').hidden = false; tourGo(0); }
  function stopTour() {
    tourIdx = -1;
    $('#tourBar').hidden = true;
    $$('.tour-focus').forEach(function (el) { el.classList.remove('tour-focus'); });
  }
  function tourGo(i) {
    if (i < 0) i = 0;
    if (i >= TOUR.length) { stopTour(); return; }
    tourIdx = i;
    var s = TOUR[i];
    $$('.tour-focus').forEach(function (el) { el.classList.remove('tour-focus'); });
    if (s.view) setView(s.view, { noScroll: true });
    $('#tourKicker').textContent = 'Guided tour · step ' + (i + 1) + ' of ' + TOUR.length;
    $('#tourTitle').textContent = s.title;
    $('#tourText').innerHTML = s.text;
    $('#tourPrev').disabled = i === 0;
    $('#tourNext').textContent = i === TOUR.length - 1 ? 'Finish' : 'Next';
    renderTourDots();
    var el = document.querySelector(s.target);
    if (el) {
      var card = el.closest('.card') || el.closest('.primer') || el;
      card.classList.add('tour-focus');
      var top = card.getBoundingClientRect().top + window.scrollY - 86;
      window.scrollTo({ top: Math.max(0, top), behavior: 'instant' });
    }
  }

  // ---------- plain-language summaries used inside every evidence card ----------
  function plainGeneText(g, cohort, flag) {
    var t = g.tumor[cohort] || {};
    var vital = g.gtex.max_tier1_tissue ? (TISSUE_SHORT[g.gtex.max_tier1_tissue] || g.gtex.max_tier1_tissue) : 'vital organs';
    var s = g.symbol + ' (' + (ROLE_LABEL[g.role] || g.role) + '). Across ' + (t.n_cohort || t.n || 'the') + ' ' + (COHORT_LABEL[cohort] || cohort) + ' samples, ' + pct(t.pct_positive) + ' express it and the median level is ' + fmt(t.median, 2) + ' (log2 scale; higher means more RNA). ';
    if (flag === 'CLEAN_VITAL_WINDOW') s += 'No vital organ reads above 2.5, so a binder should mostly meet tumour cells.';
    else if (flag === 'MODERATE_CAUTION') s += 'The highest vital-organ read is ' + fmt(g.gtex.max_tier1, 2) + ' in ' + vital + ', so some normal cells also carry the target and safety needs care.';
    else s += 'The highest vital-organ read is ' + fmt(g.gtex.max_tier1, 2) + ' in ' + vital + ': on-target damage to that organ is the main safety worry.';
    return s;
  }
  function plainBridgeText(g) {
    var id = g.ectodomain_identity_pct;
    var s = g.symbol + ' and its mouse ortholog ' + g.mouse_symbol + ' share ' + (id === null ? 'an unmeasurable fraction of' : fmt(id, 1) + '% identical') + ' letters across the part of the protein exposed outside the cell. ';
    if (g.verdict === 'Cross-Reactive scFv Candidate') s += 'The mouse gene is also expressed in RIP1-Tag2 tumours, so one binder should recognise both species.';
    else if (g.verdict === 'Requires Murine Surrogate scFv') s += 'The mouse gene is expressed in RIP1-Tag2 tumours, but the outside differs enough that a separate mouse-specific binder is needed.';
    else if (g.verdict === 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)') s += 'Mouse RIP1-Tag2 tumours read little or none of it, so testing is limited to human tumours grown in immune-deficient mice.';
    else s += 'It is a reference gene, not a CAR target.';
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
  function plainScorerText(j) {
    var head = 'This peptide scores ' + fmt(j.epirank_score, 1) + ' out of 100.';
    var tail = [];
    if (j.affinity_nm_selected_allele !== undefined && j.affinity_nm_selected_allele !== null) tail.push('With ' + j.allele + ' it binds at an IC50 of ' + fmt(j.affinity_nm_selected_allele, 1) + ' nM');
    else if (j.best_affinity_nm !== undefined && j.best_affinity_nm !== null) tail.push('Its best HLA is ' + (j.precomputed_best_allele || 'n/a') + ' at ' + fmt(j.best_affinity_nm, 1) + ' nM');
    tail.push('the ESM-2 model gives it a ' + fmt(j.tcr_immunogenicity_prob, 2) + ' probability of looking T-cell-foreign');
    if (j.mouse_identity_pct !== undefined && j.mouse_identity_pct !== null) tail.push('the same window is ' + fmt(j.mouse_identity_pct, 0) + '% identical in mouse');
    return head + ' ' + tail.join('; ') + '.' + (j.method === 'precomputed_mhcflurry_esm2' ? '' : ' (Simplified fallback model: treat as a rough guide.)');
  }

  // ================================================================== SHELL
  function setView(name, opts) {
    opts = opts || {};
    state.view = name;
    $$('#mainTabs .tab').forEach(function (b) { b.classList.toggle('is-active', b.dataset.view === name); });
    $$('.view').forEach(function (v) { v.classList.toggle('is-hidden', v.id !== 'view-' + name); });
    if (!state.rendered[name]) {
      state.rendered[name] = true;
      if (name === 'surfaceome') renderSurfaceome();
      if (name === 'bridge') renderBridge();
      if (name === 'epirank') renderEpirank();
    } else {
      requestAnimationFrame(function () { resizeCharts('#view-' + name); });
    }
    if (!opts.noScroll) window.scrollTo({ top: 0, behavior: 'smooth' });
  }

  var LENS_INFO = {
    1: { title: 'Lens 1 · CAR-NK target and vital-organ window', text: 'Vital-organ safety baseline for 16 CAR targets and 12 NK ligands or checkpoint genes. Top window candidate: ' },
    2: { title: 'Lens 2 · SSTR2 dendritic-cell epitope discovery', text: 'Strict extracellular SSTR2 windows across 12 HLA supertypes, with MHCflurry presentation and the ESM-2 TCR immunogenicity head.' },
    3: { title: 'Lens 3 · Multi-antigen TIL and immune resistance', text: 'All seven NET antigens, all topologies and all lengths. Compare strict extracellular peptides with transmembrane and intracellular windows for cross-presentation.' }
  };
  function applyLens(n, silent) {
    n = Number(n); state.lens = n;
    $$('#lensButtons .lens').forEach(function (b) { b.classList.toggle('is-active', Number(b.dataset.lens) === n); });
    var callout = $('#lensCallout');
    var info = LENS_INFO[n];
    if (n === 1) {
      state.surfaceome.role = 'CAR_Target'; state.surfaceome.cohort = 'PanNET';
      setView('surfaceome', { noScroll: true });
      if (state.rendered.surfaceome) updateSurfaceome();
      var top = topCarByCohort('PanNET')[0];
      $('#lensCalloutTitle').textContent = info.title;
      $('#lensCalloutText').textContent = info.text + (top ? top.symbol + ' (TWS ' + fmt(top.tws.PanNET.score, 1) + ')' : 'n/a') + '.';
      if (!silent) $('#chartWindow').scrollIntoView({ behavior: 'smooth', block: 'center' });
    } else if (n === 2) {
      state.epirank.gene = 'SSTR2'; state.epirank.domain = 'Strict_Extracellular'; state.epirank.length = 'All'; state.epirank.page = 0;
      setView('epirank', { noScroll: true });
      if (state.rendered.epirank) { syncPeptideControls(); updatePeptideTable(); }
      $('#lensCalloutTitle').textContent = info.title;
      $('#lensCalloutText').textContent = info.text;
      if (!silent) $('#chartResidueTrack').scrollIntoView({ behavior: 'smooth', block: 'center' });
    } else {
      state.epirank.gene = 'All'; state.epirank.domain = 'All'; state.epirank.length = 'All'; state.epirank.page = 0;
      setView('epirank', { noScroll: true });
      if (state.rendered.epirank) { syncPeptideControls(); updatePeptideTable(); }
      $('#lensCalloutTitle').textContent = info.title;
      $('#lensCalloutText').textContent = info.text;
      if (!silent) $('#pepTable').scrollIntoView({ behavior: 'smooth', block: 'center' });
    }
    callout.hidden = false;
  }
  function clearLens() {
    state.lens = null;
    $('#lensCallout').hidden = true;
    $$('#lensButtons .lens').forEach(function (b) { b.classList.remove('is-active'); });
  }

  // ================================================================== DRAWER
  function openDrawer(titleHtml, bodyHtml) {
    $('#drawerTitle').innerHTML = titleHtml;
    $('#drawerBody').innerHTML = bodyHtml;
    $('#drawerBackdrop').hidden = false;
    var d = $('#detailDrawer');
    d.classList.add('is-open'); d.setAttribute('aria-hidden', 'false');
  }
  function closeDrawer() {
    var d = $('#detailDrawer');
    d.classList.remove('is-open'); d.setAttribute('aria-hidden', 'true');
    $('#drawerBackdrop').hidden = true;
  }
  function barRow(label, value, max, colorClass, valueText) {
    var w = max > 0 ? clamp(100 * value / max, 0, 100) : 0;
    return '<div class="dr-bar-row"><span class="lbl">' + esc(label) + '</span>' +
      '<span class="bar-track"><span class="bar-fill ' + (colorClass || '') + '" style="width:' + w.toFixed(1) + '%"></span></span>' +
      '<span class="val">' + esc(valueText !== undefined ? valueText : fmt(value, 1)) + '</span></div>';
  }

  // ================================================================== VIEW 1
  function cohortGenes(cohort) {
    return DATA.surfaceome_safety.genes.filter(function (g) { return g.tumor && g.tumor[cohort] && g.tumor[cohort].median !== null && g.tumor[cohort].median !== undefined; });
  }
  function topCarByCohort(cohort) {
    return DATA.surfaceome_safety.genes
      .filter(function (g) { return g.role === 'CAR_Target' && g.tws && g.tws[cohort] && g.tws[cohort].score !== null; })
      .slice().sort(function (a, b) { return b.tws[cohort].score - a.tws[cohort].score; });
  }
  function surfaceomeRows() {
    var st = state.surfaceome, cohort = st.cohort;
    var rows = DATA.surfaceome_safety.genes.map(function (g) {
      var t = g.tumor[cohort] || {};
      var tw = (g.tws && g.tws[cohort]) || {};
      return {
        gene: g, symbol: g.symbol, mouse: g.mouse_symbol, role: g.role,
        roleLabel: ROLE_LABEL[g.role] || g.role,
        tws: num(tw.score), median: num(t.median), pct: num(t.pct_positive),
        vital: num(g.gtex.max_tier1), vitalTissue: g.gtex.max_tier1_tissue || '',
        flag: (g.tws && g.tws[cohort] && g.tws[cohort].risk_flag) || g.risk_flag || 'UNKNOWN',
        ecto: num(g.ectodomain_len), rho: num(g.replication && g.replication.spearman_rho)
      };
    });
    if (st.role !== 'All') rows = rows.filter(function (r) { return r.role === st.role; });
    if (st.query) {
      var q = st.query.toLowerCase();
      rows = rows.filter(function (r) {
        return (r.symbol + ' ' + r.mouse + ' ' + r.roleLabel + ' ' + (TISSUE_SHORT[r.vitalTissue] || r.vitalTissue) + ' ' + TIER_LABEL[r.flag]).toLowerCase().indexOf(q) >= 0;
      });
    }
    var key = st.sortKey;
    var dir = st.sortDir;
    rows.sort(function (a, b) {
      var va, vb;
      if (key === 'gene') { va = a.symbol; vb = b.symbol; }
      else if (key === 'role') { va = a.roleLabel; vb = b.roleLabel; }
      else if (key === 'flag') { va = a.flag; vb = b.flag; }
      else { va = a[key]; vb = b[key]; }
      if (va === null || va === undefined) return 1;
      if (vb === null || vb === undefined) return -1;
      if (typeof va === 'string') return dir * va.localeCompare(vb);
      return dir * (va - vb);
    });
    return rows;
  }

  function renderSurfaceome() {
    var st = state.surfaceome;
    // role chips
    var roles = ['All'];
    DATA.surfaceome_safety.genes.forEach(function (g) { if (roles.indexOf(g.role) < 0) roles.push(g.role); });
    $('#roleChips').innerHTML = roles.map(function (r) {
      var label = r === 'All' ? 'All roles' : (ROLE_LABEL[r] || r);
      var dot = r === 'All' ? '' : '<span class="chip-dot" style="background:' + (ROLE_COLOR[r] || C.slate) + '"></span>';
      return '<button class="chip' + (st.role === r ? ' is-active' : '') + '" data-role="' + esc(r) + '" type="button">' + dot + esc(label) + '</button>';
    }).join('');
    $$('#roleChips .chip').forEach(function (b) {
      b.addEventListener('click', function () {
        st.role = b.dataset.role;
        $$('#roleChips .chip').forEach(function (x) { x.classList.toggle('is-active', x === b); });
        updateSurfaceome();
      });
    });
    // cohort seg
    $$('#cohortSeg .seg-btn').forEach(function (b) {
      b.classList.toggle('is-active', b.dataset.cohort === st.cohort);
      b.addEventListener('click', function () {
        st.cohort = b.dataset.cohort;
        $$('#cohortSeg .seg-btn').forEach(function (x) { x.classList.toggle('is-active', x === b); });
        updateSurfaceome();
      });
    });
    // scorecard header
    var cols = [
      { key: 'gene', label: 'Gene', cls: '' },
      { key: 'role', label: 'Role', cls: '' },
      { key: 'tws', label: 'TWS', cls: '' },
      { key: 'median', label: 'Tumour median', cls: '' },
      { key: 'pct', label: '% positive', cls: '' },
      { key: 'vital', label: 'Max vital organ', cls: '' },
      { key: 'flag', label: 'Safety flag', cls: '' },
      { key: 'ecto', label: 'Ectodomain', cls: '' },
      { key: 'rho', label: 'Replication rho', cls: '' }
    ];
    $('#scorecardHead').innerHTML = '<tr><th>#</th>' + cols.map(function (c) {
      return '<th class="sortable" data-key="' + c.key + '">' + esc(c.label) + '<span class="arrow"></span></th>';
    }).join('') + '</tr>';
    $('#scorecardHead').addEventListener('click', function (ev) {
      var th = ev.target.closest('th.sortable'); if (!th) return;
      var key = th.dataset.key;
      if (st.sortKey === key) st.sortDir = -st.sortDir; else { st.sortKey = key; st.sortDir = (key === 'gene' || key === 'role' || key === 'flag') ? 1 : -1; }
      updateScorecard();
    });
    $('#geneSearch').addEventListener('input', function (e) { st.query = e.target.value.trim(); updateScorecard(); });
    $('#downloadScorecard').addEventListener('click', downloadScorecard);

    updateSurfaceome();
  }

  function updateSurfaceome() {
    var st = state.surfaceome;
    $$('#roleChips .chip').forEach(function (c) { c.classList.toggle('is-active', c.dataset.role === st.role); });
    $$('#cohortSeg .seg-btn').forEach(function (b) { b.classList.toggle('is-active', b.dataset.cohort === st.cohort); });
    $('#heatCohortName').textContent = COHORT_LABEL[st.cohort];
    $('#topCohortName').textContent = COHORT_LABEL[st.cohort];
    updateWindowChart();
    updateHeatmap();
    updateTopList();
    updateScorecard();
  }

  function updateWindowChart() {
    var s = DATA.surfaceome_safety, st = state.surfaceome, cohort = st.cohort;
    var genes = cohortGenes(cohort);
    if (st.role !== 'All') genes = genes.filter(function (g) { return g.role === st.role; });
    var tiers = ['CLEAN_VITAL_WINDOW', 'MODERATE_CAUTION', 'HIGH_OFF_TUMOR_RISK', 'UNKNOWN'];
    var traces = tiers.map(function (tier) {
      var pts = genes.filter(function (g) {
        var fl = (g.tws && g.tws[cohort] && g.tws[cohort].risk_flag) || g.risk_flag || 'UNKNOWN';
        return fl === tier;
      });
      if (!pts.length) return null;
      return {
        type: 'scatter', mode: 'markers+text', name: TIER_LABEL[tier],
        x: pts.map(function (g) { return g.gtex.max_tier1; }),
        y: pts.map(function (g) { return g.tumor[cohort].median; }),
        text: pts.map(function (g) { return g.role === 'CAR_Target' ? g.symbol : ''; }),
        textposition: pts.map(function (g) { return (DATA.surfaceome_safety.genes.indexOf(g) % 2 === 0) ? 'top center' : 'bottom center'; }),
        textfont: { size: 9.5, color: '#334155', family: 'Inter, sans-serif' },
        customdata: pts.map(function (g) {
          var tw = (g.tws && g.tws[cohort]) || {};
          return [g.symbol, g.mouse_symbol, ROLE_LABEL[g.role] || g.role, TISSUE_SHORT[g.gtex.max_tier1_tissue] || g.gtex.max_tier1_tissue || 'n/a', g.tumor[cohort].pct_positive, tw.score];
        }),
        hovertemplate: '<b>%{customdata[0]}</b> (mouse %{customdata[1]})<br>' +
          '%{customdata[2]}<br>Max Tier-1 organ %{x:.2f} (' + '%{customdata[3]}' + ')<br>' +
          COHORT_TITLE[cohort] + ' median %{y:.2f} · %{customdata[4]:.0f}% positive<br>TWS %{customdata[5]:.1f}<extra></extra>',
        marker: {
          size: pts.map(function (g) { return 9 + Math.pow(Math.max(0, g.tumor[cohort].pct_positive || 0), 0.9) * 0.36; }),
          color: TIER_COLORS[tier], opacity: 0.88, line: { color: '#FFFFFF', width: 1.6 }
        }
      };
    }).filter(Boolean);

    var allX = s.genes.map(function (g) { return g.gtex.max_tier1 || 0; });
    var allY = cohortGenes(cohort).map(function (g) { return g.tumor[cohort].median; });
    var xmax = Math.max.apply(null, allX.concat([5.4])) + 0.5;
    var ymax = Math.max.apply(null, allY.concat([4])) + 1.0;
    var ymin = Math.min.apply(null, allY.concat([0])) - 0.6;
    var shapes = [
      { type: 'rect', xref: 'x', yref: 'y', x0: -0.4, x1: 2.5, y0: 3.0, y1: ymax, fillcolor: 'rgba(11,122,104,0.055)', line: { width: 0 }, layer: 'below' },
      { type: 'line', x0: 2.5, x1: 2.5, y0: ymin, y1: ymax, line: { color: '#D97706', width: 1.3, dash: 'dash' } },
      { type: 'line', x0: 4.5, x1: 4.5, y0: ymin, y1: ymax, line: { color: '#E04F33', width: 1.3, dash: 'dash' } },
      { type: 'line', x0: -0.4, x1: xmax, y0: 3.0, y1: 3.0, line: { color: '#64748B', width: 1.1, dash: 'dot' } }
    ];
    var annotations = [
      { x: 1.05, y: ymax, xref: 'x', yref: 'y', text: 'Tumour-selective zone', showarrow: false, yanchor: 'top', font: { size: 10.5, color: C.emerald } },
      { x: 2.5, y: ymin, xref: 'x', yref: 'y', text: 'caution 2.5', showarrow: false, yanchor: 'bottom', xanchor: 'left', xshift: 4, font: { size: 9.5, color: '#B45309' } },
      { x: 4.5, y: ymin, xref: 'x', yref: 'y', text: 'high risk 4.5', showarrow: false, yanchor: 'bottom', xanchor: 'left', xshift: 4, font: { size: 9.5, color: '#B83A21' } },
      { x: xmax, y: 3.0, xref: 'x', yref: 'y', text: 'positive 3.0', showarrow: false, yanchor: 'bottom', xanchor: 'right', font: { size: 9.5, color: C.faint } }
    ];
    var layout = baseLayout({
      margin: { l: 62, r: 20, t: 34, b: 48 },
      xaxis: ax({ title: { text: 'Max Tier-1 vital-organ expression (log2 TPM+1)', font: { size: 11.5, color: C.muted } }, range: [-0.4, xmax] }),
      yaxis: ax({ title: { text: COHORT_LABEL[cohort] + ' median (log2 normalised +1)', font: { size: 11.5, color: C.muted } }, range: [ymin, ymax] }),
      shapes: shapes, annotations: annotations, legend: { orientation: 'h', y: 1.06, x: 0, font: { size: 11 } }
    });
    var el = document.getElementById('chartWindow');
    Plotly.react(el, traces, layout, PLOT_CONFIG);
    if (!el._atlasClickBound) {
      el._atlasClickBound = true;
      el.on('plotly_click', function (ev) {
        var p = ev.points && ev.points[0];
        if (p && p.customdata && p.customdata[0]) openGeneDrawer(p.customdata[0]);
      });
    }
  }

  function updateHeatmap() {
    var s = DATA.surfaceome_safety, st = state.surfaceome, cohort = st.cohort;
    var cohortCols = ['PanNET', 'siNET', 'rNET', 'GSE118014'];
    var t1 = (s.meta.thresholds && s.meta.thresholds.tier1_vital_tissues) || [];
    var t2 = (s.meta.thresholds && s.meta.thresholds.tier2_reference_tissues) || [];
    var cols = cohortCols.concat(t1, t2);
    var labels = ['PanNET', 'siNET', 'rNET', 'GSE118014'].concat(
      t1.map(function (t) { return TISSUE_SHORT[t] || t; }),
      t2.map(function (t) { return TISSUE_SHORT[t] || t; })
    );
    var genes = s.genes.slice().sort(function (a, b) {
      var sa = (a.tws && a.tws[cohort] && a.tws[cohort].score) || -1;
      var sb = (b.tws && b.tws[cohort] && b.tws[cohort].score) || -1;
      return sb - sa;
    });
    var z = genes.map(function (g) {
      return cols.map(function (c) {
        if (cohortCols.indexOf(c) >= 0) return g.tumor[c] ? num(g.tumor[c].median) : null;
        if (g.gtex.tier1 && c in g.gtex.tier1) return num(g.gtex.tier1[c]);
        if (g.gtex.tier2 && c in g.gtex.tier2) return num(g.gtex.tier2[c]);
        return null;
      });
    });
    var zmax = 0;
    z.forEach(function (row) { row.forEach(function (v) { if (v !== null && v > zmax) zmax = v; }); });
    zmax = Math.max(8, Math.ceil(zmax));
    var scale = [
      [0, '#F4F8FC'], [0.18, '#DCEBF9'], [0.38, '#9CC9EF'], [0.58, '#4D9BDA'],
      [0.76, '#1170BE'], [0.9, '#0A4F8C'], [1, '#083A69']
    ];
    var trace = {
      type: 'heatmap', z: z, x: labels, y: genes.map(function (g) { return g.symbol; }),
      colorscale: scale, zmin: 0, zmax: zmax, xgap: 2, ygap: 2,
      hovertemplate: '%{y} · %{x}: %{z:.2f}<extra></extra>',
      colorbar: { thickness: 11, len: 0.55, x: 1.015, outlinewidth: 0, tickfont: { size: 10, color: C.faint }, title: { text: 'log2', side: 'right', font: { size: 10, color: C.faint } } }
    };
    var layout = baseLayout({
      margin: { l: 74, r: 50, t: 56, b: 74 },
      xaxis: ax({ tickangle: -32, tickfont: { size: 10, color: C.faint }, side: 'bottom', showgrid: false }),
      yaxis: ax({ tickfont: { size: 10.5, color: C.ink2 }, showgrid: false, autorange: 'reversed' }),
      shapes: [
        { type: 'line', xref: 'paper', yref: 'paper', x0: 4 / cols.length, x1: 4 / cols.length, y0: 0, y1: 1, line: { color: '#CBD5E1', width: 1.2 } },
        { type: 'line', xref: 'paper', yref: 'paper', x0: (4 + t1.length) / cols.length, x1: (4 + t1.length) / cols.length, y0: 0, y1: 1, line: { color: '#CBD5E1', width: 1.2 } }
      ],
      annotations: [
        { xref: 'paper', yref: 'paper', x: 2 / cols.length, y: 1.045, text: 'Tumour cohorts', showarrow: false, font: { size: 10.5, color: C.cobaltDeep, family: 'Inter, sans-serif' } },
        { xref: 'paper', yref: 'paper', x: (4 + t1.length / 2) / cols.length, y: 1.045, text: 'Tier-1 vital organs', showarrow: false, font: { size: 10.5, color: '#B83A21' } },
        { xref: 'paper', yref: 'paper', x: (4 + t1.length + t2.length / 2) / cols.length, y: 1.045, text: 'Tier-2 GI and endocrine reference', showarrow: false, font: { size: 10.5, color: C.teal } }
      ],
      hovermode: 'closest'
    });
    var el = document.getElementById('chartHeatmap');
    Plotly.react(el, [trace], layout, PLOT_CONFIG);
    if (!el._atlasClickBound) {
      el._atlasClickBound = true;
      el.on('plotly_click', function (ev) {
        var p = ev.points && ev.points[0];
        if (p && p.y) openGeneDrawer(p.y);
      });
    }
  }

  function updateTopList() {
    var cohort = state.surfaceome.cohort;
    var top = topCarByCohort(cohort).slice(0, 6);
    $('#topCandidates').innerHTML = top.map(function (g, i) {
      var tw = g.tws[cohort], t = g.tumor[cohort];
      var flag = tw.risk_flag;
      return '<li class="top-item" data-symbol="' + esc(g.symbol) + '">' +
        '<span class="top-rank">' + String(i + 1).padStart(2, '0') + '</span>' +
        '<span><span class="top-gene">' + esc(g.symbol) + '</span> <span class="badge ' + tierBadgeClass(flag) + '">' + esc(TIER_LABEL[flag] || flag) + '</span>' +
        '<div class="top-meta">' + pct(t.pct_positive) + ' positive · max vital ' + fmt(g.gtex.max_tier1, 2) + ' (' + esc(TISSUE_SHORT[g.gtex.max_tier1_tissue] || 'n/a') + ')</div></span>' +
        '<span class="top-score">' + fmt(tw.score, 1) + '</span>' +
        '<span class="top-bar"><span style="width:' + clamp(tw.score, 0, 100).toFixed(1) + '%"></span></span></li>';
    }).join('');
    $$('#topCandidates .top-item').forEach(function (li) {
      li.addEventListener('click', function () { openGeneDrawer(li.dataset.symbol); });
    });
  }

  function tierBadgeClass(flag) {
    if (flag === 'CLEAN_VITAL_WINDOW') return 'badge-clean';
    if (flag === 'MODERATE_CAUTION') return 'badge-caution';
    if (flag === 'HIGH_OFF_TUMOR_RISK') return 'badge-high';
    return 'badge-unknown';
  }

  function updateScorecard() {
    var st = state.surfaceome;
    var rows = surfaceomeRows();
    $$('#scorecardHead th.sortable').forEach(function (th) {
      var arrow = th.querySelector('.arrow');
      if (th.dataset.key === st.sortKey) arrow.textContent = st.sortDir > 0 ? '▲' : '▼';
      else arrow.textContent = '';
    });
    $('#scoreCount').textContent = rows.length + ' of ' + DATA.surfaceome_safety.genes.length + ' genes';
    $('#scorecardBody').innerHTML = rows.map(function (r, i) {
      var g = r.gene;
      var twBar = r.tws === null ? '' : '<span class="bar-cell"><span class="bar-track"><span class="bar-fill" style="width:' + clamp(r.tws, 0, 100).toFixed(1) + '%"></span></span><b class="num">' + fmt(r.tws, 1) + '</b></span>';
      return '<tr data-symbol="' + esc(r.symbol) + '">' +
        '<td class="num sub">' + (i + 1) + '</td>' +
        '<td><span class="gene-cell">' + esc(r.symbol) + '</span> <span class="sub">' + esc(r.mouse) + '</span></td>' +
        '<td><span class="badge badge-role"><span class="chip-dot" style="background:' + (ROLE_COLOR[r.role] || C.slate) + '"></span>' + esc(r.roleLabel) + '</span></td>' +
        '<td>' + twBar + '</td>' +
        '<td class="num">' + fmt(r.median, 2) + '</td>' +
        '<td class="num">' + pct(r.pct) + '</td>' +
        '<td class="num">' + fmt(r.vital, 2) + ' <span class="sub">' + esc(TISSUE_SHORT[r.vitalTissue] || r.vitalTissue) + '</span></td>' +
        '<td><span class="badge ' + tierBadgeClass(r.flag) + '">' + esc(TIER_LABEL[r.flag] || r.flag) + '</span></td>' +
        '<td class="num">' + (r.ecto === null ? 'n/a' : fmtInt(r.ecto) + ' aa') + '</td>' +
        '<td class="num">' + fmt(r.rho, 3) + '</td></tr>';
    }).join('');
    $$('#scorecardBody tr').forEach(function (tr) {
      tr.addEventListener('click', function () { openGeneDrawer(tr.dataset.symbol); });
    });
  }

  function downloadScorecard() {
    var rows = surfaceomeRows();
    var cohort = state.surfaceome.cohort;
    var head = ['symbol', 'mouse_symbol', 'role', 'tws_' + cohort, 'tumor_median', 'pct_positive', 'max_tier1_vital', 'max_tier1_tissue', 'risk_flag', 'ectodomain_aa', 'replication_rho'];
    var lines = [head.join(',')].concat(rows.map(function (r) {
      return [r.symbol, r.mouse, r.role, r.tws, r.median, r.pct, r.vital, r.vitalTissue, r.flag, r.ecto, r.rho].map(function (v) { return v === null || v === undefined ? '' : String(v); }).join(',');
    }));
    var blob = new Blob([lines.join('\n')], { type: 'text/csv;charset=utf-8' });
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = 'net-immunoatlas_scorecard_' + cohort + '.csv';
    document.body.appendChild(a); a.click(); a.remove();
    toast('Scorecard CSV exported');
  }

  function openGeneDrawer(symbol) {
    var g = DATA.surfaceome_safety.genes.filter(function (x) { return x.symbol === symbol; })[0];
    if (!g) return;
    var cohort = state.surfaceome.cohort;
    var tw = g.tws[cohort] || {};
    var t = g.tumor[cohort] || {};
    var title = esc(g.symbol) + ' <span class="sub">' + esc(g.mouse_symbol) + ' · ' + esc(ROLE_LABEL[g.role] || g.role) + ' · ' + esc(TIER_LABEL[g.tws[cohort].risk_flag] || '') + '</span>';
    var flag = g.tws[cohort].risk_flag || g.risk_flag;
    var twsBars = ['PanNET', 'siNET', 'rNET', 'GSE118014'].map(function (c) {
      var w = (g.tws[c] || {});
      return barRow(COHORT_LABEL[c] + ' TWS', w.score || 0, 100, '', fmt(w.score, 1));
    }).join('');
    var comp = g.tws[cohort] || {};
    var compRows =
      barRow('Window component (60%)', 60 * (comp.window_norm || 0), 100, 'is-emerald', fmt(60 * (comp.window_norm || 0), 1)) +
      barRow('Positivity component (30%)', 30 * (comp.pct_positive_norm || 0), 100, '', fmt(30 * (comp.pct_positive_norm || 0), 1)) +
      barRow('Ectodomain component (10%)', comp.has_ectodomain ? 10 : 0, 100, 'is-amber', comp.has_ectodomain ? '10.0' : '0.0');
    var tRows = ['PanNET', 'siNET', 'rNET', 'GSE118014', 'PanNET_Primary', 'PanNET_Metastasis'].map(function (c) {
      var v = g.tumor[c] || {};
      return '<tr><td>' + esc(COHORT_LABEL[c] || c) + '</td><td class="num">' + (v.n ? v.n : 'n/a') + '</td><td class="num">' + fmt(v.median, 2) + '</td><td class="num">' + fmt(v.p25, 2) + ' - ' + fmt(v.p75, 2) + '</td><td class="num">' + pct(v.pct_positive) + '</td></tr>';
    }).join('');
    var tier1 = Object.keys(g.gtex.tier1 || {}).map(function (k) { return [k, g.gtex.tier1[k]]; }).sort(function (a, b) { return b[1] - a[1]; });
    var tierBars = tier1.map(function (p) { return barRow(TISSUE_SHORT[p[0]] || p[0], p[1], 13, p[1] > 4.5 ? 'is-coral' : (p[1] > 2.5 ? 'is-amber' : 'is-emerald'), fmt(p[1], 2)); }).join('');
    var tier2 = Object.keys(g.gtex.tier2 || {}).map(function (k) { return [k, g.gtex.tier2[k]]; }).sort(function (a, b) { return b[1] - a[1]; });
    var tier2Txt = tier2.slice(0, 4).map(function (p) { return (TISSUE_SHORT[p[0]] || p[0]) + ' ' + fmt(p[1], 2); }).join(' · ');
    var fih = flag === 'CLEAN_VITAL_WINDOW'
      ? 'No Tier-1 vital organ exceeds 2.5 log2 TPM+1: a tumour-selective window is available.'
      : (flag === 'MODERATE_CAUTION'
        ? 'At least one Tier-1 vital organ sits between 2.5 and 4.5 log2 TPM+1: on-target, off-tumour toxicity is plausible and needs a safety switch or affinity tuning.'
        : 'At least one Tier-1 vital organ exceeds 4.5 log2 TPM+1: high first-in-human on-target, off-tumour risk.');
    var plainGene = plainGeneText(g, cohort, flag);
    var body =
      '<div class="dr-section dr-plain"><span class="dr-plain-tag">In plain words</span><div class="dr-note">' + esc(plainGene) + '</div></div>' +
      '<div class="dr-badges">' +
        '<span class="badge ' + tierBadgeClass(flag) + '">' + esc(TIER_LABEL[flag] || flag) + '</span>' +
        '<span class="badge badge-role">' + esc(ROLE_LABEL[g.role] || g.role) + '</span>' +
        (g.has_ectodomain ? '<span class="badge badge-strict">Ectodomain ' + fmtInt(g.ectodomain_len) + ' aa</span>' : '<span class="badge badge-unknown">No extracellular topology annotation</span>') +
      '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Therapeutic Window Score (' + esc(COHORT_LABEL[cohort]) + ')</div>' +
        '<div class="dr-bars">' + twsBars + '</div>' +
        '<div class="dr-note" style="margin-top:8px">Raw window = ' + fmt(comp.raw_window, 2) + ' (tumour median minus 1.25 × max Tier-1 minus 0.35 × mean Tier-1).</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Score composition</div><div class="dr-bars">' + compRows + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Tumour expression by cohort</div>' +
        '<table class="dr-mini-table"><thead><tr><th>Cohort</th><th>n</th><th>Median</th><th>IQR</th><th>% positive</th></tr></thead><tbody>' + tRows + '</tbody></table>' +
        '<div class="dr-note" style="margin-top:8px">Replication across the 28-gene panel (GSE98894 PanNET versus GSE118014): Spearman rho = ' + fmt(g.replication && g.replication.spearman_rho, 3) + '.</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Tier-1 vital organs (log2 TPM+1, GTEx v10)</div><div class="dr-bars">' + tierBars + '</div>' +
        '<div class="dr-note" style="margin-top:8px">Tier-2 reference: ' + esc(tier2Txt) + '.</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">First-in-human read</div><div class="dr-note">' + esc(fih) + '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Identifiers</div><div class="dr-kv">' +
        '<span class="k">Human UniProt</span><span class="v">' + esc(g.uniprot_human) + '</span>' +
        '<span class="k">Mouse UniProt</span><span class="v">' + esc(g.uniprot_mouse) + '</span>' +
        '<span class="k">Ectodomain source</span><span class="v">' + esc(g.ectodomain_source) + '</span>' +
        '<span class="k">Protein length</span><span class="v">' + fmtInt(g.human_protein_len) + ' aa</span>' +
      '</div></div>';
    openDrawer(title, body);
  }

  // ================================================================== VIEW 2
  var BRIDGE_DEFAULT = ['Sstr2', 'Dll3', 'Ncam1', 'Cd276', 'Sez6', 'Pvr', 'Ulbp1', 'Tgfb1'];

  function renderBridge() {
    var b = DATA.riptag2_bridge;
    var assayed = b.genes.filter(function (g) { return g.assayed_in_GSE73514; });
    state.bridge.selected = assayed.filter(function (g) { return BRIDGE_DEFAULT.indexOf(g.mouse_symbol) >= 0; }).map(function (g) { return g.mouse_symbol; });
    if (!state.bridge.selected.length) state.bridge.selected = assayed.slice(0, 6).map(function (g) { return g.mouse_symbol; });
    // trajectory chips
    var chips = b.genes.map(function (g) {
      var ok = g.assayed_in_GSE73514;
      return '<button class="chip chip-gene' + (state.bridge.selected.indexOf(g.mouse_symbol) >= 0 ? ' is-active' : '') + '" data-mouse="' + esc(g.mouse_symbol) + '" type="button"' + (ok ? '' : ' disabled title="Not on GPL6246"') + '>' + esc(g.symbol) + '</button>';
    }).join('');
    $('#trajectoryChips').innerHTML = chips;
    $$('#trajectoryChips .chip').forEach(function (chip) {
      chip.addEventListener('click', function () {
        var m = chip.dataset.mouse;
        var i = state.bridge.selected.indexOf(m);
        if (i >= 0) { if (state.bridge.selected.length <= 1) return; state.bridge.selected.splice(i, 1); }
        else state.bridge.selected.push(m);
        chip.classList.toggle('is-active');
        updateTrajectory(); updateProgressionChips();
      });
    });
    $('#bridgeSelectAll').addEventListener('click', function () {
      state.bridge.selected = assayed.map(function (g) { return g.mouse_symbol; });
      $$('#trajectoryChips .chip').forEach(function (c) { if (!c.disabled) c.classList.add('is-active'); });
      updateTrajectory(); updateProgressionChips();
    });
    $('#bridgeSelectDefault').addEventListener('click', function () {
      state.bridge.selected = assayed.filter(function (g) { return BRIDGE_DEFAULT.indexOf(g.mouse_symbol) >= 0; }).map(function (g) { return g.mouse_symbol; });
      $$('#trajectoryChips .chip').forEach(function (c) { c.classList.toggle('is-active', state.bridge.selected.indexOf(c.dataset.mouse) >= 0); });
      updateTrajectory(); updateProgressionChips();
    });
    // stage stack
    var stages = b.meta.stages;
    $('#stageStack').innerHTML = stages.map(function (s, i) {
      return '<div class="stage-item' + (i === 2 ? ' is-switch' : '') + '">' +
        '<span class="stage-num">' + (i + 1) + '</span>' +
        '<span><div class="stage-name">' + esc(s) + '</div><div class="stage-meta">' + esc(STAGE_DESC[i] || '') + '</div></span>' +
        '<span class="stage-count">n=' + (b.meta.stage_n[s] || 0) + '</span></div>';
    }).join('');
    // domain pills
    renderDomainPills();
    // bridge table
    var car = b.genes.filter(function (g) { return g.role === 'CAR_Target'; }).slice().sort(function (x, y) {
      var order = { 'Cross-Reactive scFv Candidate': 0, 'Requires Murine Surrogate scFv': 1, 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)': 2 };
      var ox = order[x.verdict] !== undefined ? order[x.verdict] : 9;
      var oy = order[y.verdict] !== undefined ? order[y.verdict] : 9;
      var d = ox - oy;
      if (d !== 0) return d;
      return (y.ectodomain_identity_pct || 0) - (x.ectodomain_identity_pct || 0);
    });
    $('#bridgeTableBody').innerHTML = car.map(function (g) {
      var s = DATA.surfaceome_safety.genes.filter(function (x) { return x.symbol === g.symbol; })[0];
      var pan = s ? s.tumor.PanNET : {};
      var v = verdictBadge(g.verdict);
      return '<tr data-symbol="' + esc(g.symbol) + '">' +
        '<td><span class="gene-cell">' + esc(g.symbol) + '</span> <span class="sub">' + esc(g.mouse_symbol) + '</span></td>' +
        '<td class="mono sub">' + esc(g.uniprot_human) + ' / ' + esc(g.uniprot_mouse) + '</td>' +
        '<td class="num"><b>' + (g.ectodomain_identity_pct === null ? 'n/a' : fmt(g.ectodomain_identity_pct, 1) + '%') + '</b> <span class="sub">' + (g.ectodomain_len_human ? g.ectodomain_len_human + ' aa' : '') + '</span></td>' +
        '<td class="num">' + fmt(g.stage_median['Insulinoma Tumor'], 2) + (g.assayed_in_GSE73514 ? '' : ' <span class="sub">not on array</span>') + '</td>' +
        '<td class="num">' + fmt(pan.median, 2) + '</td>' +
        '<td class="num">' + pct(pan.pct_positive) + '</td>' +
        '<td>' + v + '</td></tr>';
    }).join('');
    $$('#bridgeTableBody tr').forEach(function (tr) {
      tr.addEventListener('click', function () { openBridgeDrawer(tr.dataset.symbol); });
    });
    updateTrajectory();
    updateQuadrant();
    updateProgressionChips();
  }

  function verdictBadge(v) {
    if (v === 'Cross-Reactive scFv Candidate') return '<span class="badge badge-cross">Cross-reactive scFv</span>';
    if (v === 'Requires Murine Surrogate scFv') return '<span class="badge badge-surrogate">Murine surrogate</span>';
    if (v === 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)') return '<span class="badge badge-nsg">NSG xenograft only</span>';
    return '<span class="badge badge-ref">Reference</span>';
  }
  function verdictColor(v) {
    if (v === 'Cross-Reactive scFv Candidate') return C.emerald;
    if (v === 'Requires Murine Surrogate scFv') return C.amber;
    if (v === 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)') return C.coral;
    return C.slate;
  }

  function renderDomainPills() {
    var doms = DATA.riptag2_bridge.sstr2.domains;
    if (state.bridge.domain >= doms.length) state.bridge.domain = 0;
    $('#sstr2DomainPills').innerHTML = doms.map(function (d, i) {
      var cls = d.identity_pct === 100 ? 'is-full' : 'is-partial';
      return '<button class="domain-pill' + (i === state.bridge.domain ? ' is-active' : '') + '" data-idx="' + i + '" type="button">' +
        '<div class="dp-name">' + esc(d.name) + '</div>' +
        '<div class="dp-id ' + cls + '">' + fmt(d.identity_pct, 1) + '%</div>' +
        '<div class="dp-range">aa ' + d.start + '-' + d.end + '</div></button>';
    }).join('');
    $$('#sstr2DomainPills .domain-pill').forEach(function (b) {
      b.addEventListener('click', function () {
        state.bridge.domain = Number(b.dataset.idx);
        renderDomainPills();
      });
    });
    updateDomainAlign();
  }

  function updateDomainAlign() {
    var d = DATA.riptag2_bridge.sstr2.domains[state.bridge.domain];
    if (!d) { $('#domainAlign').innerHTML = ''; return; }
    var h = d.human_seq || '', m = d.mouse_seq || '';
    var L = Math.max(h.length, m.length);
    var rowsHtml = '';
    function row(label, seq) {
      var out = '';
      for (var i = 0; i < L; i++) {
        var a = i < h.length ? h[i] : '-';
        var b = i < m.length ? m[i] : '-';
        var isMatch = a === b && a !== '-';
        var isGap = a === '-' || b === '-';
        out += '<span class="seq-char ' + (isMatch ? 'match' : (isGap ? 'gap' : 'mismatch')) + '">' + esc(seq[i] || '-') + '</span>';
      }
      return '<div class="seq-row"><span class="seq-label">' + esc(label) + '</span><span class="seq-chars">' + out + '</span></div>';
    }
    var matches = 0;
    for (var i = 0; i < L; i++) { if (h[i] && h[i] === m[i]) matches++; }
    rowsHtml += row('Human', h) + row('Mouse', m) +
      '<div class="seq-legend"><span><span class="seq-char match">A</span> identical</span><span><span class="seq-char mismatch">A</span> mismatch</span><span><b>' + matches + ' / ' + h.length + ' (' + fmt(d.identity_pct, 1) + '%)</b></span></div>' +
      '<div class="domain-meta">' + esc(d.name) + ' · residues ' + d.start + '-' + d.end + ' · ' + d.human_seq.length + ' aa' + (d.identical ? ' · 100% conserved human to mouse' : ' · species divergence') + '</div>';
    $('#domainAlign').innerHTML = rowsHtml;
  }

  function updateTrajectory() {
    var b = DATA.riptag2_bridge;
    var stages = b.meta.stages;
    var x = STAGE_SHORT.slice(0, stages.length);
    var traces = [];
    b.genes.forEach(function (g) {
      if (state.bridge.selected.indexOf(g.mouse_symbol) < 0) return;
      if (!g.assayed_in_GSE73514) return;
      var i = b.genes.indexOf(g);
      var col = GENE_COLORS[i % GENE_COLORS.length];
      traces.push({
        type: 'scatter', mode: 'lines+markers', name: g.symbol,
        x: x,
        y: stages.map(function (s) { return g.stage_median[s]; }),
        line: { color: col, width: 2.6, shape: 'spline', smoothing: 0.6 },
        marker: { size: 7.5, color: col, line: { color: '#FFFFFF', width: 1.4 } },
        customdata: stages.map(function (s) { return [s, (g.stage_values[s] || []).length]; }),
        hovertemplate: '<b>' + esc(g.symbol) + '</b> · %{customdata[0]}<br>median %{y:.2f} log2 · n=%{customdata[1]}<extra></extra>'
      });
    });
    var layout = baseLayout({
      margin: { l: 60, r: 18, t: 30, b: 56 },
      xaxis: ax({ title: { text: 'RIP1-Tag2 progression stage', font: { size: 11.5, color: C.muted } }, showgrid: false }),
      yaxis: ax({ title: { text: 'log2 RMA median expression', font: { size: 11.5, color: C.muted } } }),
      shapes: [{ type: 'rect', xref: 'x', yref: 'paper', x0: 1.5, x1: 2.5, y0: 0, y1: 1, fillcolor: 'rgba(217,119,6,0.06)', line: { width: 0 }, layer: 'below' }],
      legend: { orientation: 'h', y: 1.05, x: 0, font: { size: 11 } }
    });
    Plotly.react(document.getElementById('chartTrajectory'), traces, layout, PLOT_CONFIG);
  }

  function updateQuadrant() {
    var b = DATA.riptag2_bridge;
    var pts = b.genes.filter(function (g) {
      return g.ectodomain_identity_pct !== null && g.stage_median['Insulinoma Tumor'] !== null;
    });
    var verdicts = ['Cross-Reactive scFv Candidate', 'Requires Murine Surrogate scFv', 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)', 'Reference (not a CAR target)'];
    var shortV = { 'Cross-Reactive scFv Candidate': 'Cross-reactive scFv', 'Requires Murine Surrogate scFv': 'Murine surrogate', 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)': 'NSG xenograft only', 'Reference (not a CAR target)': 'Reference / non-CAR' };
    var traces = verdicts.map(function (v) {
      var sub = pts.filter(function (g) { return g.verdict === v; });
      if (!sub.length) return null;
      return {
        type: 'scatter', mode: 'markers+text', name: shortV[v],
        x: sub.map(function (g) { return g.ectodomain_identity_pct; }),
        y: sub.map(function (g) { return g.stage_median['Insulinoma Tumor']; }),
        text: sub.map(function (g) { return g.symbol; }),
        textposition: sub.map(function (g) { return (DATA.riptag2_bridge.genes.indexOf(g) % 2 === 0) ? 'top center' : 'bottom center'; }),
        textfont: { size: 9.5, color: '#334155' },
        customdata: sub.map(function (g) {
          var s = DATA.surfaceome_safety.genes.filter(function (x) { return x.symbol === g.symbol; })[0];
          return [g.symbol, g.mouse_symbol, g.verdict, g.ectodomain_len_human, s ? s.tumor.PanNET.median : null, s ? s.tumor.PanNET.pct_positive : null];
        }),
        hovertemplate: '<b>%{customdata[0]}</b> (mouse %{customdata[1]})<br>Ectodomain identity %{x:.1f}% · %{customdata[3]} aa<br>RIP1-Tag2 insulinoma %{y:.2f} log2<br>Human PanNET median %{customdata[4]:.2f} · %{customdata[5]:.0f}% positive<br>%{customdata[2]}<extra></extra>',
        marker: {
          size: sub.map(function (g) {
            var s = DATA.surfaceome_safety.genes.filter(function (x) { return x.symbol === g.symbol; })[0];
            var med = s ? s.tumor.PanNET.median : 0;
            return 10 + clamp((med || 0) * 1.1, 0, 17);
          }),
          color: verdictColor(v), opacity: 0.86, line: { color: '#FFFFFF', width: 1.5 }
        }
      };
    }).filter(Boolean);
    var layout = baseLayout({
      margin: { l: 62, r: 20, t: 34, b: 48 },
      xaxis: ax({ title: { text: 'Human-mouse extracellular ectodomain identity (%)', font: { size: 11.5, color: C.muted } }, range: [20, 104] }),
      yaxis: ax({ title: { text: 'RIP1-Tag2 insulinoma median (log2 RMA)', font: { size: 11.5, color: C.muted } } }),
      shapes: [
        { type: 'line', x0: 85, x1: 85, y0: 0, y1: 1, yref: 'paper', line: { color: '#0B7A68', width: 1.3, dash: 'dash' } },
        { type: 'line', y0: 5, y1: 5, x0: 0, x1: 1, xref: 'paper', line: { color: '#D97706', width: 1.3, dash: 'dash' } }
      ],
      annotations: [
        { x: 94, y: 14.6, text: 'cross-reactive window', showarrow: false, font: { size: 10.5, color: C.emerald } },
        { x: 22, y: 14.6, text: 'murine surrogate needed', showarrow: false, font: { size: 10.5, color: '#9A5707' }, xanchor: 'left' }
      ],
      legend: { orientation: 'h', y: 1.06, x: 0, font: { size: 11 } }
    });
    var el = document.getElementById('chartQuadrant');
    Plotly.react(el, traces, layout, PLOT_CONFIG);
    if (!el._atlasClickBound) {
      el._atlasClickBound = true;
      el.on('plotly_click', function (ev) {
        var p = ev.points && ev.points[0];
        if (p && p.customdata && p.customdata[0]) openBridgeDrawer(p.customdata[0]);
      });
    }
  }

  function updateProgressionChips() {
    var b = DATA.riptag2_bridge;
    var prog = b.human_progression_GSE73339.gene_medians;
    var selSyms = b.genes.filter(function (g) { return state.bridge.selected.indexOf(g.mouse_symbol) >= 0; }).map(function (g) { return g.symbol; });
    var avail = selSyms.filter(function (s) { return prog[s]; });
    $('#progressionChips').innerHTML = '<span class="filter-label">Genes</span>' + b.genes.map(function (g) {
      if (!prog[g.symbol]) return '';
      return '<button class="chip chip-gene' + (state.bridge.selected.indexOf(g.mouse_symbol) >= 0 ? ' is-active' : '') + '" data-mouse="' + esc(g.mouse_symbol) + '" type="button">' + esc(g.symbol) + '</button>';
    }).join('') + '<button class="chip" id="progAllBtn" type="button">All tracked</button>';
    $$('#progressionChips .chip[data-mouse]').forEach(function (chip) {
      chip.addEventListener('click', function () {
        var m = chip.dataset.mouse;
        var i = state.bridge.selected.indexOf(m);
        if (i >= 0) state.bridge.selected.splice(i, 1); else state.bridge.selected.push(m);
        $$('#trajectoryChips .chip').forEach(function (c) { c.classList.toggle('is-active', state.bridge.selected.indexOf(c.dataset.mouse) >= 0); });
        updateProgressionChips(); updateTrajectory();
      });
    });
    var allBtn = $('#progAllBtn');
    if (allBtn) allBtn.addEventListener('click', function () {
      state.bridge.selected = b.genes.filter(function (g) { return g.assayed_in_GSE73514; }).map(function (g) { return g.mouse_symbol; });
      $$('#trajectoryChips .chip').forEach(function (c) { c.classList.toggle('is-active', !c.disabled); });
      updateProgressionChips(); updateTrajectory();
    });
    renderProgression(avail);
  }

  function renderProgression(syms) {
    var prog = DATA.riptag2_bridge.human_progression_GSE73339.gene_medians;
    if (!syms || !syms.length) syms = Object.keys(prog).filter(function (s) { return prog[s]; }).slice(0, 8);
    var traces = syms.map(function (s, i) {
      var p = prog[s];
      var col = GENE_COLORS[i % GENE_COLORS.length];
      return {
        type: 'scatter', mode: 'lines+markers', showlegend: false,
        x: [p.primary_median, p.metastasis_median], y: [s, s],
        customdata: [[p.primary_median, p.metastasis_median], [p.primary_median, p.metastasis_median]],
        line: { color: col, width: 2.4 }, marker: { size: 9, color: [col, '#FFFFFF'], line: { color: col, width: 2.2 } },
        hovertemplate: '<b>' + esc(s) + '</b><br>Primary %{customdata[0]:.2f} · Metastasis %{customdata[1]:.2f}<extra></extra>'
      };
    });
    var layout = baseLayout({
      margin: { l: 70, r: 20, t: 16, b: 44 },
      xaxis: ax({ title: { text: 'Median log2 expression (GSE73339 human PanNET)', font: { size: 11.5, color: C.muted } } }),
      yaxis: ax({ type: 'category', showgrid: false, tickfont: { size: 11, color: C.ink2 } }),
      annotations: [
        { xref: 'paper', yref: 'paper', x: 0.02, y: 1.06, text: 'Hollow marker = metastasis', showarrow: false, font: { size: 10.5, color: C.faint } }
      ]
    });
    Plotly.react(document.getElementById('chartProgression'), traces, layout, PLOT_CONFIG);
  }

  function openBridgeDrawer(symbol) {
    var g = DATA.riptag2_bridge.genes.filter(function (x) { return x.symbol === symbol; })[0];
    if (!g) return;
    var s = DATA.surfaceome_safety.genes.filter(function (x) { return x.symbol === symbol; })[0];
    var stages = DATA.riptag2_bridge.meta.stages;
    var stageRows = stages.map(function (st) {
      var vals = g.stage_values[st] || [];
      return barRow(st, g.stage_median[st] === null ? 0 : g.stage_median[st], 15, '', g.stage_median[st] === null ? 'not assayed' : fmt(g.stage_median[st], 2) + ' (n=' + vals.length + ')');
    }).join('');
    var prog = DATA.riptag2_bridge.human_progression_GSE73339.gene_medians[g.symbol];
    var progHtml = prog
      ? '<div class="dr-kv"><span class="k">Primary median</span><span class="v">' + fmt(prog.primary_median, 2) + '</span>' +
        '<span class="k">Metastasis median</span><span class="v">' + fmt(prog.metastasis_median, 2) + '</span>' +
        '<span class="k">Delta (met minus primary)</span><span class="v">' + fmt(prog.delta_met_minus_primary, 2) + '</span></div>'
      : '<div class="dr-note">Not represented on the GSE73339 matrix.</div>';
    var plainBridge = plainBridgeText(g);
    var body =
      '<div class="dr-section dr-plain"><span class="dr-plain-tag">In plain words</span><div class="dr-note">' + esc(plainBridge) + '</div></div>' +
      '<div class="dr-badges">' + verdictBadge(g.verdict) +
        '<span class="badge badge-role">' + esc(ROLE_LABEL[g.role] || g.role) + '</span>' +
        (g.assayed_in_GSE73514 ? '' : '<span class="badge badge-unknown">Not on GPL6246 array</span>') +
      '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Cross-species identity</div><div class="dr-kv">' +
        '<span class="k">Ectodomain identity</span><span class="v">' + (g.ectodomain_identity_pct === null ? 'not computable' : fmt(g.ectodomain_identity_pct, 1) + '%') + '</span>' +
        '<span class="k">Human ectodomain</span><span class="v">' + fmtInt(g.ectodomain_len_human) + ' aa (' + esc(g.ectodomain_source_human) + ')</span>' +
        '<span class="k">Mouse ectodomain</span><span class="v">' + fmtInt(g.ectodomain_len_mouse) + ' aa (' + esc(g.ectodomain_source_mouse) + ')</span>' +
        '<span class="k">Human / mouse length</span><span class="v">' + fmtInt(g.human_len) + ' / ' + fmtInt(g.mouse_len) + ' aa</span>' +
        '<span class="k">UniProt</span><span class="v">' + esc(g.uniprot_human) + ' / ' + esc(g.uniprot_mouse) + '</span>' +
        '<span class="k">Mouse probe</span><span class="v">' + esc(g.mouse_probe || 'n/a') + '</span>' +
      '</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">RIP1-Tag2 stage medians (log2 RMA)</div><div class="dr-bars">' + stageRows + '</div>' +
        '<div class="dr-note" style="margin-top:8px">Tumour versus normal log2 fold change: ' + fmt(g.tumor_vs_normal_log2fc, 2) + '. Expressed in RIP1-Tag2 tumour: ' + (g.expressed_in_rip1tag2_tumor ? 'yes' : 'no') + '. Expressed in human PanNET: ' + (g.expressed_in_human_pannet ? 'yes' : 'no') + '.</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Human primary versus metastasis (GSE73339)</div>' + progHtml + '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Verdict rule</div><div class="dr-note">' + esc(verdictExplanation(g.verdict)) + '</div></div>' +
      (s ? '<button class="btn" id="drToSurface" type="button">Open surfaceome card for ' + esc(symbol) + '</button>' : '');
    openDrawer(esc(g.symbol) + ' <span class="sub">' + esc(g.mouse_symbol) + ' · cross-species bridge</span>', body);
    var btn = $('#drToSurface');
    if (btn) btn.addEventListener('click', function () { closeDrawer(); setView('surfaceome'); openGeneDrawer(symbol); });
  }

  function verdictExplanation(v) {
    if (v === 'Cross-Reactive scFv Candidate') return 'Ectodomain identity at or above 85% and clear RIP1-Tag2 tumour expression: a single cross-reactive scFv can cover human xenografts and the immunocompetent mouse model.';
    if (v === 'Requires Murine Surrogate scFv') return 'Expressed in both species but ectodomain identity below 85% or not computable: develop a murine surrogate binder for the RIP1-Tag2 arm.';
    if (v === 'NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)') return 'Low or absent RIP1-Tag2 expression, or no direct murine ortholog: evaluation is limited to human xenografts in NSG mice.';
    return 'Reference gene outside the CAR target set.';
  }

  // ================================================================== VIEW 3
  function renderEpirank() {
    var e = DATA.sstr2_epirank;
    renderEpirankStats();
    renderValidationCharts();
    renderResidueTrack();
    renderDomainRibbon();
    renderHlaHeatmap();
    setupPeptideControls();
    setupScorer();
    updatePeptideTable();
  }

  function renderEpirankStats() {
    var e = DATA.sstr2_epirank, v = e.validation, m = v.meta;
    var folds = v.fold_auroc || [];
    var foldTxt = folds.length ? fmt(Math.min.apply(null, folds), 3) + ' to ' + fmt(Math.max.apply(null, folds), 3) : 'n/a';
    var tiles = [
      { label: 'OOF ROC-AUC', value: fmt(v.auroc, 4), sub: 'GroupKFold, human IEDB class-I' },
      { label: 'OOF PR-AUC', value: fmt(v.auprc, 4), sub: 'positive rate ' + pct((m.positive_rate || 0) * 100, 1) },
      { label: 'Biophysical only AUROC', value: fmt(v.auroc_biophysical_only, 4), sub: '8 TCR-contact features, no ESM-2' },
      { label: 'Training peptides', value: fmtInt(m.n_train), sub: fmtInt(m.n_assays) + ' assays · ' + fmtInt(m.n_positive) + ' positive' },
      { label: 'Peptides scored', value: fmtInt(e.meta.n_peptides_total), sub: (e.meta.candidate_genes || []).length + ' antigens × lengths 8-11' },
      { label: 'Fold spread', value: foldTxt, sub: '5 folds, group = central 5-mer' }
    ];
    $('#epirankStats').innerHTML = tiles.map(function (t) {
      return '<div class="stat-tile"><div class="stat-label">' + esc(t.label) + '</div><div class="stat-value">' + esc(t.value) + '</div><div class="stat-sub">' + esc(t.sub) + '</div></div>';
    }).join('');
    $('#valMeta').innerHTML = 'Model: ESM-2 650M embeddings (mean + TCR bulge + max) + physics + sequence descriptors<br>' +
      'Head A: PCA-256 → LightGBM · Head B: MLP 768-192 · equal-weight blend · every metric is out-of-fold.';
  }

  function renderValidationCharts() {
    var v = DATA.sstr2_epirank.validation;
    // ROC
    Plotly.react(document.getElementById('chartRoc'), [
      { type: 'scatter', mode: 'lines', name: 'ESM-2 + MHC head', x: v.roc.fpr, y: v.roc.tpr, line: { color: C.cobalt, width: 2.6 }, fill: 'tozeroy', fillcolor: 'rgba(0,102,204,0.07)', hovertemplate: 'FPR %{x:.3f} · TPR %{y:.3f}<extra></extra>' },
      { type: 'scatter', mode: 'lines', name: 'chance', x: [0, 1], y: [0, 1], line: { color: '#94A3B8', width: 1.2, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 48, r: 12, t: 30, b: 42 },
      title: { text: 'ROC · AUROC ' + fmt(v.auroc, 4), font: { size: 12, color: C.ink2 }, x: 0.02, xanchor: 'left' },
      xaxis: ax({ title: { text: 'False positive rate', font: { size: 10.5, color: C.muted } }, range: [0, 1] }),
      yaxis: ax({ title: { text: 'True positive rate', font: { size: 10.5, color: C.muted } }, range: [0, 1.02] }),
      showlegend: false
    }), PLOT_CONFIG);
    // PR
    Plotly.react(document.getElementById('chartPr'), [
      { type: 'scatter', mode: 'lines', name: 'Precision-recall', x: v.pr.recall, y: v.pr.precision, line: { color: C.violet, width: 2.6 }, fill: 'tozeroy', fillcolor: 'rgba(107,63,160,0.07)', hovertemplate: 'Recall %{x:.3f} · Precision %{y:.3f}<extra></extra>' }
    ], baseLayout({
      margin: { l: 48, r: 12, t: 30, b: 42 },
      title: { text: 'Precision-recall · AUPRC ' + fmt(v.auprc, 4), font: { size: 12, color: C.ink2 }, x: 0.02, xanchor: 'left' },
      xaxis: ax({ title: { text: 'Recall', font: { size: 10.5, color: C.muted } }, range: [0, 1] }),
      yaxis: ax({ title: { text: 'Precision', font: { size: 10.5, color: C.muted } }, range: [0, 1.02] }),
      showlegend: false
    }), PLOT_CONFIG);
    // Calibration
    var cal = v.calibration || [];
    Plotly.react(document.getElementById('chartCalib'), [
      { type: 'scatter', mode: 'lines+markers', name: 'Observed', x: cal.map(function (c) { return c.mean_pred; }), y: cal.map(function (c) { return c.observed; }), line: { color: C.teal, width: 2.4 }, marker: { size: 7, color: C.teal, line: { color: '#FFFFFF', width: 1.3 } }, customdata: cal.map(function (c) { return c.n; }), hovertemplate: 'predicted %{x:.3f} · observed %{y:.3f} · n=%{customdata}<extra></extra>' },
      { type: 'scatter', mode: 'lines', name: 'ideal', x: [0, 1], y: [0, 1], line: { color: '#94A3B8', width: 1.2, dash: 'dash' }, hoverinfo: 'skip' }
    ], baseLayout({
      margin: { l: 48, r: 12, t: 30, b: 42 },
      title: { text: 'Calibration (10 quantile bins)', font: { size: 12, color: C.ink2 }, x: 0.02, xanchor: 'left' },
      xaxis: ax({ title: { text: 'Mean predicted probability', font: { size: 10.5, color: C.muted } }, range: [0, 1] }),
      yaxis: ax({ title: { text: 'Observed positive rate', font: { size: 10.5, color: C.muted } }, range: [0, 1] }),
      showlegend: false
    }), PLOT_CONFIG);
    // Importance
    var imp = v.physchem_importance || {};
    var keys = Object.keys(imp).sort(function (a, b) { return imp[a] - imp[b]; });
    Plotly.react(document.getElementById('chartImportance'), [
      { type: 'bar', orientation: 'h', x: keys.map(function (k) { return imp[k]; }), y: keys.map(function (k) { return k.replace(/_/g, ' '); }), marker: { color: C.amber, opacity: 0.9 }, hovertemplate: '%{y}: %{x:.0f} gain<extra></extra>' }
    ], baseLayout({
      margin: { l: 110, r: 14, t: 30, b: 42 },
      title: { text: 'TCR-contact feature importance', font: { size: 12, color: C.ink2 }, x: 0.02, xanchor: 'left' },
      xaxis: ax({ title: { text: 'LightGBM gain', font: { size: 10.5, color: C.muted } } }),
      yaxis: ax({ tickfont: { size: 10, color: C.ink2 }, showgrid: false }),
      showlegend: false
    }), PLOT_CONFIG);
  }

  function topologyColor(t) {
    if (t === 'Extracellular') return 'rgba(0,102,204,0.13)';
    if (t === 'Juxtamembrane') return 'rgba(14,138,138,0.13)';
    if (t === 'Transmembrane') return 'rgba(100,116,139,0.16)';
    return 'rgba(148,163,184,0.10)';
  }

  function renderResidueTrack() {
    var e = DATA.sstr2_epirank, topo = e.topology, res = topo.residues;
    var x = res.map(function (r) { return r.pos; });
    var epi = res.map(function (r) { return r.max_epirank; });
    var ptcr = res.map(function (r) { return 100 * r.max_p_tcr; });
    var shapes = [];
    var start = 0;
    for (var i = 1; i <= res.length; i++) {
      if (i === res.length || res[i].topology !== res[start].topology) {
        shapes.push({
          type: 'rect', xref: 'x', yref: 'paper', x0: res[start].pos - 0.5, x1: res[i - 1].pos + 0.5, y0: 0, y1: 1,
          fillcolor: topologyColor(res[start].topology), line: { width: 0 }, layer: 'below'
        });
        start = i;
      }
    }
    var anns = [];
    (topo.extracellular_segments || []).forEach(function (seg, idx) {
      var names = (topo.domains || []).map(function (d) { return d.name; });
      var nm = names[idx] || ('ECD' + (idx + 1));
      anns.push({ x: (seg[0] + seg[1]) / 2, y: 1.035, xref: 'x', yref: 'paper', text: nm, showarrow: false, font: { size: 10.5, color: C.cobaltDeep, family: 'Inter, sans-serif' } });
    });
    var traces = [
      { type: 'scatter', mode: 'lines', name: 'Max NET-EpiRank', x: x, y: epi, line: { color: C.cobalt, width: 2.2 }, fill: 'tozeroy', fillcolor: 'rgba(0,102,204,0.08)',
        customdata: res.map(function (r) { return [r.aa, r.topology, r.conserved_mouse ? 'yes' : 'no', r.n_peptides]; }),
        hovertemplate: '<b>R%{x} %{customdata[0]}</b> · %{customdata[1]}<br>Max EpiRank %{y:.1f}<br>Conserved in mouse: %{customdata[2]} · %{customdata[3]} covering peptides<extra></extra>' },
      { type: 'scatter', mode: 'lines', name: 'Max ESM-2 TCR prob ×100', x: x, y: ptcr, line: { color: C.violet, width: 1.7, dash: 'dot' }, hoverinfo: 'skip' }
    ];
    var layout = baseLayout({
      margin: { l: 56, r: 20, t: 58, b: 46 },
      xaxis: ax({ title: { text: 'SSTR2 residue (P30874)', font: { size: 11.5, color: C.muted } }, range: [0.5, res.length + 0.5], dtick: 25 }),
      yaxis: ax({ title: { text: 'Score (0-100)', font: { size: 11.5, color: C.muted } }, range: [0, 100] }),
      shapes: shapes, annotations: anns,
      legend: { orientation: 'h', y: 1.12, x: 0, font: { size: 11 } }
    });
    Plotly.react(document.getElementById('chartResidueTrack'), traces, layout, PLOT_CONFIG);
  }

  function epiColor(v) {
    var t = clamp((v || 0) / 100, 0, 1);
    var stops = [[0, [227, 240, 251]], [0.4, [111, 180, 232]], [0.75, [11, 111, 194]], [1, [6, 61, 116]]];
    for (var i = 1; i < stops.length; i++) {
      if (t <= stops[i][0]) {
        var a = stops[i - 1], b = stops[i];
        var f = (t - a[0]) / (b[0] - a[0]);
        return 'rgb(' + Math.round(a[1][0] + f * (b[1][0] - a[1][0])) + ',' + Math.round(a[1][1] + f * (b[1][1] - a[1][1])) + ',' + Math.round(a[1][2] + f * (b[1][2] - a[1][2])) + ')';
      }
    }
    return 'rgb(6,61,116)';
  }

  function renderDomainRibbon() {
    var topo = DATA.sstr2_epirank.topology, res = topo.residues;
    var runs = [];
    var start = 0;
    for (var i = 1; i <= res.length; i++) {
      if (i === res.length || res[i].topology !== res[start].topology) {
        runs.push({ topology: res[start].topology, start: res[start].pos, end: res[i - 1].pos, items: res.slice(start, i) });
        start = i;
      }
    }
    var tmC = 0, extC = 0, cytoC = 0;
    var lastCytoIdx = -1;
    runs.forEach(function (r, i) { if (r.topology === 'Cytoplasmic') lastCytoIdx = i; });
    runs.forEach(function (r, i) {
      var name, cls;
      if (r.topology === 'Transmembrane') { tmC += 1; name = 'TM' + tmC; cls = 'rt-tm'; }
      else if (r.topology === 'Extracellular') { extC += 1; name = extC === 1 ? 'ECD1' : 'ECL' + (extC - 1); cls = 'rt-ext'; }
      else if (r.topology === 'Juxtamembrane') { name = 'JM'; cls = 'rt-jux'; }
      else {
        cytoC += 1;
        name = (i === lastCytoIdx && r.end === res.length) ? 'C-tail' : 'ICL' + cytoC;
        cls = 'rt-cyto';
      }
      r.name = name; r.cls = cls;
    });
    $('#domainRibbon').innerHTML = runs.map(function (r) {
      var cells = r.items.map(function (it) {
        var bg = epiColor(it.max_epirank);
        var t = clamp((it.max_epirank || 0) / 100, 0, 1);
        var color = t > 0.6 ? '#FFFFFF' : '#0B2540';
        var title = 'R' + it.pos + ' ' + it.aa + ' · ' + it.topology + ' · EpiRank ' + fmt(it.max_epirank, 1) + ' · pTCR ' + fmt(it.max_p_tcr, 3) + ' · ' + it.n_peptides + ' peptides · ' + (it.conserved_mouse ? 'conserved in mouse' : 'mouse mismatch');
        return '<button class="res-cell' + (it.conserved_mouse ? ' is-conserved' : '') + '" data-pos="' + it.pos + '" type="button" title="' + esc(title) + '" style="background:' + bg + ';color:' + color + '">' + esc(it.aa) + '</button>';
      }).join('');
      return '<div class="ribbon-row"><div class="ribbon-tag"><div class="rt-name">' + esc(r.name) + '</div>' +
        '<div class="rt-range">' + r.start + '-' + r.end + ' (' + (r.end - r.start + 1) + ' aa)</div>' +
        '<span class="rt-type ' + r.cls + '">' + (r.topology === 'Transmembrane' ? 'TM helix' : (r.topology === 'Extracellular' ? 'extracellular' : (r.topology === 'Juxtamembrane' ? 'juxta ±5' : 'cytoplasmic'))) + '</span></div>' +
        '<div class="ribbon-cells">' + cells + '</div></div>';
    }).join('');
    $('#domainRibbon').onclick = function (ev) {
      var btn = ev.target.closest('.res-cell'); if (!btn) return;
      openResidueDrawer(Number(btn.dataset.pos));
    };
  }

  function openResidueDrawer(pos) {
    var e = DATA.sstr2_epirank;
    var r = e.topology.residues.filter(function (x) { return x.pos === pos; })[0];
    if (!r) return;
    var cover = e.sstr2_peptides.filter(function (p) { return p.start <= pos && p.end >= pos; }).sort(function (a, b) { return b.epirank - a.epirank; }).slice(0, 8);
    var rows = cover.map(function (p) {
      return '<tr data-pep="' + esc(p.peptide) + '" data-gene="SSTR2"><td>' + esc(p.peptide) + '</td><td class="num">' + p.start + '-' + p.end + '</td><td class="num">' + p.length + '</td><td class="num">' + fmt(p.epirank, 1) + '</td><td class="num">' + fmt(p.best_affinity_nm, 0) + '</td></tr>';
    }).join('');
    var plainRes = plainResidueText(r);
    var body =
      '<div class="dr-section dr-plain"><span class="dr-plain-tag">In plain words</span><div class="dr-note">' + esc(plainRes) + '</div></div>' +
      '<div class="dr-badges"><span class="badge badge-strict">' + esc(r.topology) + '</span>' +
      '<span class="badge ' + (r.conserved_mouse ? 'badge-clean' : 'badge-caution') + '">' + (r.conserved_mouse ? 'Conserved in mouse' : 'Mouse mismatch') + '</span></div>' +
      '<div class="dr-section"><div class="dr-section-title">Residue ' + r.pos + ' · ' + esc(r.aa) + '</div><div class="dr-kv">' +
      '<span class="k">Max NET-EpiRank</span><span class="v">' + fmt(r.max_epirank, 1) + '</span>' +
      '<span class="k">Max ESM-2 TCR probability</span><span class="v">' + fmt(r.max_p_tcr, 3) + '</span>' +
      '<span class="k">Covering peptides</span><span class="v">' + r.n_peptides + '</span></div></div>' +
      '<div class="dr-section"><div class="dr-section-title">Top peptides covering this residue</div>' +
      '<table class="dr-mini-table"><thead><tr><th>Peptide</th><th>Range</th><th>Len</th><th>EpiRank</th><th>Best IC50</th></tr></thead><tbody>' + rows + '</tbody></table></div>';
    openDrawer('R' + r.pos + ' ' + esc(r.aa) + ' <span class="sub">SSTR2 residue card</span>', body);
    $$('#drawerBody tr[data-pep]').forEach(function (tr) {
      tr.style.cursor = 'pointer';
      tr.addEventListener('click', function () { openPeptideDrawer(tr.dataset.pep, tr.dataset.gene); });
    });
  }

  function renderHlaHeatmap() {
    var e = DATA.sstr2_epirank;
    var hla = e.meta.hla_panel;
    var top = e.sstr2_peptides.slice(0, 20);
    var x = hla.map(function (a) { return a.replace('HLA-', ''); });
    var y = top.map(function (p) { return p.peptide + ' ' + p.start + '-' + p.end; });
    var z = top.map(function (p) { return p.affinities_nm.map(function (a) { return -Math.log10(Math.max(a, 1)); }); });
    var text = top.map(function (p) { return p.affinities_nm.map(function (a) { return a < 10 ? a.toFixed(1) : String(Math.round(a)); }); });
    var trace = {
      type: 'heatmap', z: z, x: x, y: y, text: text, customdata: top.map(function (p) { return p.presentation_percentile; }),
      colorscale: [[0, '#F1F5F9'], [0.35, '#BFDBFE'], [0.65, '#60A5FA'], [0.85, '#1D6FC0'], [1, '#0B3B6B']],
      zmin: -5, zmax: 0, xgap: 2, ygap: 2,
      texttemplate: '%{text}',
      hovertemplate: '%{y}<br>%{x}: %{text} nM · presentation pct %{customdata:.2f}<extra></extra>',
      colorbar: { thickness: 11, len: 0.6, x: 1.015, tickvals: [-5, -4, -3, -2, -1, 0], ticktext: ['10^5', '10^4', '10^3', '10^2', '10', '1'], title: { text: 'IC50 nM', side: 'right', font: { size: 10, color: C.faint } }, tickfont: { size: 9.5, color: C.faint } }
    };
    var layout = baseLayout({
      margin: { l: 96, r: 54, t: 20, b: 58 },
      xaxis: ax({ tickangle: -32, tickfont: { size: 10, color: C.ink2 }, showgrid: false, side: 'bottom' }),
      yaxis: ax({ tickfont: { size: 9.5, color: C.ink2, family: 'SF Mono, Consolas, monospace' }, showgrid: false, autorange: 'reversed' }),
      hovermode: 'closest'
    });
    var el = document.getElementById('chartHlaHeatmap');
    Plotly.react(el, [trace], layout, PLOT_CONFIG);
    if (!el._atlasClickBound) {
      el._atlasClickBound = true;
      el.on('plotly_click', function (ev) {
        var p = ev.points && ev.points[0];
        if (p && p.y) openPeptideDrawer(String(p.y).split(' ')[0], 'SSTR2');
      });
    }
  }

  // ---------------- peptide table ----------------
  function setupPeptideControls() {
    var e = DATA.sstr2_epirank;
    var genes = ['SSTR2', 'All'].concat((e.meta.candidate_genes || []).filter(function (g) { return g !== 'SSTR2'; }));
    $('#pepGene').innerHTML = genes.map(function (g) {
      return '<option value="' + esc(g) + '"' + (g === state.epirank.gene ? ' selected' : '') + '>' + esc(g === 'All' ? 'All genes (top 60 each)' : g) + '</option>';
    }).join('');
    $('#pepAllele').innerHTML = e.meta.hla_panel.map(function (a) {
      return '<option value="' + esc(a) + '"' + (a === state.epirank.allele ? ' selected' : '') + '>' + esc(a) + '</option>';
    }).join('');
    $('#pepGene').addEventListener('change', function (ev) { state.epirank.gene = ev.target.value; state.epirank.page = 0; updatePeptideTable(); });
    $('#pepAllele').addEventListener('change', function (ev) { state.epirank.allele = ev.target.value; state.epirank.page = 0; updatePeptideTable(); });
    $('#pepSearch').addEventListener('input', function (ev) { state.epirank.query = ev.target.value.trim().toUpperCase(); state.epirank.page = 0; updatePeptideTable(); });
    $$('#pepDomainChips .chip').forEach(function (c) {
      c.addEventListener('click', function () {
        state.epirank.domain = c.dataset.domain; state.epirank.page = 0;
        $$('#pepDomainChips .chip').forEach(function (x) { x.classList.toggle('is-active', x === c); });
        updatePeptideTable();
      });
    });
    $$('#pepLengthChips .chip').forEach(function (c) {
      c.addEventListener('click', function () {
        state.epirank.length = c.dataset.length; state.epirank.page = 0;
        $$('#pepLengthChips .chip').forEach(function (x) { x.classList.toggle('is-active', x === c); });
        updatePeptideTable();
      });
    });
    var cols = [
      { key: 'peptide', label: 'Peptide' },
      { key: 'gene', label: 'Gene' },
      { key: 'start', label: 'Position' },
      { key: 'length', label: 'Len' },
      { key: 'domain', label: 'Topology' },
      { key: 'best_allele', label: 'Best HLA' },
      { key: 'best_affinity_nm', label: 'Best IC50' },
      { key: 'allele_affinity', label: 'Allele IC50' },
      { key: 'p_tcr', label: 'ESM-2 pTCR' },
      { key: 'hla_promiscuity_fraction', label: 'Promiscuity' },
      { key: 'epirank', label: 'EpiRank' }
    ];
    $('#pepHead').innerHTML = '<tr><th>#</th>' + cols.map(function (c) {
      return '<th class="sortable" data-key="' + c.key + '">' + esc(c.label) + '<span class="arrow"></span></th>';
    }).join('') + '</tr>';
    $('#pepHead').addEventListener('click', function (ev) {
      var th = ev.target.closest('th.sortable'); if (!th) return;
      var key = th.dataset.key;
      var st = state.epirank;
      if (st.sortKey === key) st.sortDir = -st.sortDir;
      else { st.sortKey = key; st.sortDir = (key === 'peptide' || key === 'gene' || key === 'domain' || key === 'best_allele') ? 1 : -1; }
      st.page = 0;
      updatePeptideTable();
    });
  }

  function syncPeptideControls() {
    var st = state.epirank;
    var geneSel = $('#pepGene'); if (geneSel) geneSel.value = st.gene;
    var alleleSel = $('#pepAllele'); if (alleleSel) alleleSel.value = st.allele;
    $$('#pepDomainChips .chip').forEach(function (c) { c.classList.toggle('is-active', c.dataset.domain === st.domain); });
    $$('#pepLengthChips .chip').forEach(function (c) { c.classList.toggle('is-active', c.dataset.length === st.length); });
    var s = $('#pepSearch'); if (s && s.value.trim().toUpperCase() !== st.query) s.value = st.query;
  }

  function peptideDataset() {
    var e = DATA.sstr2_epirank, st = state.epirank;
    var rows;
    if (st.gene === 'SSTR2') rows = e.sstr2_peptides.slice();
    else if (st.gene === 'All') rows = e.peptides.slice();
    else rows = e.peptides.filter(function (p) { return p.gene === st.gene; });
    var seen = {};
    rows = rows.filter(function (r) {
      var k = r.gene + '|' + r.peptide + '|' + r.start + '|' + r.length;
      if (seen[k]) return false; seen[k] = true; return true;
    });
    if (st.domain !== 'All') rows = rows.filter(function (r) { return r.domain === st.domain; });
    if (st.length !== 'All') rows = rows.filter(function (r) { return String(r.length) === String(st.length); });
    if (st.query) rows = rows.filter(function (r) { return r.peptide.indexOf(st.query) >= 0 || (r.gene || '').toUpperCase().indexOf(st.query) >= 0; });
    var hlaIdx = e.meta.hla_panel.indexOf(st.allele);
    rows = rows.map(function (r) {
      return Object.assign({}, r, { allele_affinity: (r.affinities_nm && hlaIdx >= 0) ? r.affinities_nm[hlaIdx] : null });
    });
    var key = st.sortKey, dir = st.sortDir;
    rows.sort(function (a, b) {
      var va = a[key], vb = b[key];
      if (key === 'peptide' || key === 'gene' || key === 'domain' || key === 'best_allele') {
        return dir * String(va).localeCompare(String(vb));
      }
      if (va === null || va === undefined) return 1;
      if (vb === null || vb === undefined) return -1;
      return dir * (va - vb);
    });
    return rows;
  }

  function updatePeptideTable() {
    var e = DATA.sstr2_epirank, st = state.epirank;
    var rows = peptideDataset();
    var total = rows.length;
    var pages = Math.max(1, Math.ceil(total / st.pageSize));
    if (st.page >= pages) st.page = pages - 1;
    if (st.page < 0) st.page = 0;
    var slice = rows.slice(st.page * st.pageSize, (st.page + 1) * st.pageSize);
    $$('#pepHead th.sortable').forEach(function (th) {
      var arrow = th.querySelector('.arrow');
      if (th.dataset.key === st.sortKey) arrow.textContent = st.sortDir > 0 ? '▲' : '▼'; else arrow.textContent = '';
    });
    $('#pepCount').textContent = total + ' peptides in view';
    $('#pepBody').innerHTML = slice.map(function (p, i) {
      var db = PEPTIDE_DOMAIN_BADGE[p.domain] || ['badge-tmintra', p.domain];
      var pctc = clamp(100 * (p.p_tcr || 0), 0, 100);
      var epi = clamp(p.epirank || 0, 0, 100);
      return '<tr data-pep="' + esc(p.peptide) + '" data-gene="' + esc(p.gene) + '">' +
        '<td class="num sub">' + (st.page * st.pageSize + i + 1) + '</td>' +
        '<td class="mono"><b>' + esc(p.peptide) + '</b></td>' +
        '<td><span class="sub">' + esc(p.gene) + '</span></td>' +
        '<td class="num">' + p.start + '-' + p.end + '</td>' +
        '<td class="num">' + p.length + '</td>' +
        '<td><span class="badge ' + db[0] + '">' + esc(db[1]) + '</span></td>' +
        '<td><span class="sub">' + esc(p.best_allele ? p.best_allele.replace('HLA-', '') : '') + '</span></td>' +
        '<td class="num">' + (p.best_affinity_nm < 10 ? fmt(p.best_affinity_nm, 1) : fmtInt(p.best_affinity_nm)) + ' nM</td>' +
        '<td class="num">' + (p.allele_affinity === null ? 'n/a' : (p.allele_affinity < 10 ? fmt(p.allele_affinity, 1) : fmtInt(p.allele_affinity)) + ' nM') + '</td>' +
        '<td><span class="bar-cell"><span class="bar-track"><span class="bar-fill is-violet" style="width:' + pctc.toFixed(1) + '%"></span></span><span class="num">' + fmt(p.p_tcr, 2) + '</span></span></td>' +
        '<td class="num">' + (p.n_binders_500nm !== undefined ? p.n_binders_500nm + '/12' : 'n/a') + '</td>' +
        '<td><span class="bar-cell"><span class="bar-track"><span class="bar-fill" style="width:' + epi.toFixed(1) + '%"></span></span><b class="num">' + fmt(p.epirank, 1) + '</b></span></td></tr>';
    }).join('') || '<tr><td colspan="12" class="sub" style="padding:18px">No peptides match the current filters.</td></tr>';
    $$('#pepBody tr[data-pep]').forEach(function (tr) {
      tr.addEventListener('click', function () { openPeptideDrawer(tr.dataset.pep, tr.dataset.gene); });
    });
    $('#pepPager').innerHTML = '<span>Showing ' + (total === 0 ? 0 : st.page * st.pageSize + 1) + '-' + Math.min(total, (st.page + 1) * st.pageSize) + ' of ' + total + '</span>' +
      '<span class="pager-btns"><button id="pepPrev"' + (st.page <= 0 ? ' disabled' : '') + ' type="button">← Prev</button>' +
      '<span class="num">page ' + (st.page + 1) + ' / ' + pages + '</span>' +
      '<button id="pepNext"' + (st.page >= pages - 1 ? ' disabled' : '') + ' type="button">Next →</button></span>';
    var prev = $('#pepPrev'), next = $('#pepNext');
    if (prev) prev.addEventListener('click', function () { st.page = Math.max(0, st.page - 1); updatePeptideTable(); });
    if (next) next.addEventListener('click', function () { st.page = Math.min(pages - 1, st.page + 1); updatePeptideTable(); });
  }

  function findPeptide(peptide, gene) {
    var e = DATA.sstr2_epirank;
    var pools = gene === 'SSTR2' ? [e.sstr2_peptides, e.peptides] : [e.peptides, e.sstr2_peptides];
    for (var i = 0; i < pools.length; i++) {
      var hit = pools[i].filter(function (p) { return p.peptide === peptide && (p.gene === gene || !gene); })[0];
      if (hit) return hit;
    }
    return null;
  }

  function openPeptideDrawer(peptide, gene) {
    var p = findPeptide(peptide, gene);
    if (!p) { toast('Peptide not found in the payload'); return; }
    var e = DATA.sstr2_epirank;
    var hla = e.meta.hla_panel;
    var cells = hla.map(function (a, i) {
      var aff = p.affinities_nm ? p.affinities_nm[i] : null;
      var pp = p.presentation_percentile ? p.presentation_percentile[i] : null;
      var bg, fg;
      if (aff === null || aff === undefined) { bg = '#F1F5F9'; fg = C.faint; }
      else if (aff < 50) { bg = '#0B5CAD'; fg = '#FFFFFF'; }
      else if (aff < 500) { bg = '#CFE4FA'; fg = '#0B3B6B'; }
      else { bg = '#F8FAFC'; fg = '#64748B'; }
      var valTxt = aff === null || aff === undefined ? 'n/a' : (aff < 10 ? Number(aff).toFixed(1) : String(Math.round(aff)));
      return '<div class="allele-cell" title="' + esc(a) + ' · IC50 ' + valTxt + ' nM · presentation pct ' + (pp === null || pp === undefined ? 'n/a' : fmt(pp, 2)) + '" style="background:' + bg + ';color:' + fg + '">' +
        '<span class="ac-name">' + esc(a.replace('HLA-', '')) + '</span><span class="ac-val">' + esc(valTxt) + '</span></div>';
    }).join('');
    var db = PEPTIDE_DOMAIN_BADGE[p.domain] || ['badge-tmintra', p.domain];
    var plainPep = plainPeptideText(p);
    var body =
      '<div class="dr-section dr-plain"><span class="dr-plain-tag">In plain words</span><div class="dr-note">' + esc(plainPep) + '</div></div>' +
      '<div class="dr-badges"><span class="badge ' + db[0] + '">' + esc(db[1]) + '</span>' +
        '<span class="badge badge-role">' + esc(p.gene) + ' · ' + p.start + '-' + p.end + '</span>' +
        '<span class="badge badge-role">length ' + p.length + '</span>' +
        (p.mouse_identity_pct !== null && p.mouse_identity_pct !== undefined ? '<span class="badge ' + (p.mouse_identity_pct >= 80 ? 'badge-clean' : 'badge-caution') + '">mouse ' + fmt(p.mouse_identity_pct, 0) + '%</span>' : '') +
        (p.shared_panel_8mer_core ? '<span class="badge badge-caution">shared 8-mer core</span>' : '<span class="badge badge-clean">unique 8-mer core</span>') +
      '</div>' +
      '<div class="dr-section"><div class="dr-section-title">Composite scores</div><div class="dr-bars">' +
        barRow('NET-EpiRank (0-100)', p.epirank, 100, '', fmt(p.epirank, 1)) +
        barRow('ESM-2 TCR probability', p.p_tcr, 1, 'is-violet', fmt(p.p_tcr, 3)) +
        barRow('HLA promiscuity (' + (p.n_binders_500nm || 0) + '/12)', p.hla_promiscuity_fraction, 1, 'is-amber', fmt(p.hla_promiscuity_fraction, 2)) +
        barRow('Best presentation percentile', clamp(2 - Math.min(2, p.best_presentation_percentile), 0, 2), 2, 'is-emerald', fmt(p.best_presentation_percentile, 2)) +
      '</div>' +
      '<div class="dr-note" style="margin-top:8px">Best allele <b>' + esc(p.best_allele) + '</b> · best IC50 <b>' + fmt(p.best_affinity_nm, 2) + ' nM</b> · strong binders (<50 nM) across 12 HLA: <b>' + (p.n_strong_binders || 0) + '</b>.</div></div>' +
      '<div class="dr-section"><div class="dr-section-title">12-HLA supertype affinities (nM)</div><div class="allele-strip">' + cells + '</div>' +
        '<div class="dr-note" style="margin-top:9px">Colour: deep blue &lt; 50 nM (strong), pale blue &lt; 500 nM (weak or moderate), grey above. Numbers are MHCflurry 2.1.2 IC50 with empty flanks.</div></div>' +
      (p.gene === 'SSTR2' ? '<div class="dr-section"><div class="dr-section-title">Mouse conservation</div><div class="dr-note">Window identity human P30874 versus mouse P30875: <b>' + fmt(p.mouse_identity_pct, 1) + '%</b>. Shared 8-mer core with the reference panel: ' + (p.shared_panel_8mer_core ? 'yes' : 'no') + '.</div></div>' : '');
    openDrawer(esc(p.peptide) + ' <span class="sub">' + esc(p.gene) + ' · residues ' + p.start + '-' + p.end + ' · ' + esc(p.domain.replace(/_/g, ' ')) + '</span>', body);
  }

  // ---------------- live scorer ----------------
  function setupScorer() {
    var e = DATA.sstr2_epirank;
    var sel = $('#scoreAllele');
    sel.innerHTML = e.meta.hla_panel.map(function (a) {
      return '<option value="' + esc(a) + '">' + esc(a) + '</option>';
    }).join('');
    if (sel.value !== state.epirank.allele) sel.value = 'HLA-A*02:01';
    // presets from SSTR2 domains
    var presets = [];
    (e.topology.domains || []).forEach(function (d) {
      if (d.human_seq && d.human_seq.length >= 9) presets.push({ label: d.name + ' · ' + d.human_seq.slice(0, 9), seq: d.human_seq.slice(0, 9) });
    });
    if (e.sstr2_peptides && e.sstr2_peptides[0]) presets.push({ label: 'top · ' + e.sstr2_peptides[0].peptide, seq: e.sstr2_peptides[0].peptide });
    presets = presets.slice(0, 6);
    $('#presetRow').innerHTML = presets.map(function (p) {
      return '<button class="preset" type="button" data-seq="' + esc(p.seq) + '">' + esc(p.label) + '</button>';
    }).join('');
    $$('#presetRow .preset').forEach(function (b) {
      b.addEventListener('click', function () {
        $('#scoreSeq').value = b.dataset.seq;
        runScorer();
      });
    });
    $('#scoreBtn').addEventListener('click', runScorer);
    $('#scoreSeq').addEventListener('keydown', function (ev) { if (ev.key === 'Enter') runScorer(); });
  }

  function anchorFitLocal(seq, allele) {
    var a = DATA.sstr2_epirank.allele_anchors;
    var block = (a && a.alleles && (a.alleles[allele] || a.alleles.pooled)) || null;
    if (!block) return 0.5;
    var p2 = block.p2 || {}, pC = block.pC || {};
    var m2 = 0, mC = 0;
    Object.keys(p2).forEach(function (k) { if (p2[k] > m2) m2 = p2[k]; });
    Object.keys(pC).forEach(function (k) { if (pC[k] > mC) mC = pC[k]; });
    var v2 = m2 > 0 ? Math.min(1, (p2[seq[1]] || 0) / m2) : 0;
    var vC = mC > 0 ? Math.min(1, (pC[seq[seq.length - 1]] || 0) / mC) : 0;
    return Number((0.55 * v2 + 0.45 * vC).toFixed(3));
  }
  function tcrBiophysLocal(seq) {
    var core = seq.length >= 8 ? seq.slice(3, -1) : seq;
    if (!core) core = seq;
    var hydro = 0, arom = 0;
    for (var i = 0; i < core.length; i++) { hydro += KD[core[i]] || 0; if ('FWY'.indexOf(core[i]) >= 0) arom++; }
    hydro /= core.length; arom /= core.length;
    return Number(clamp(0.42 + 0.08 * hydro + 0.65 * arom, 0.05, 1.0).toFixed(3));
  }
  function lookupLocal(peptide) {
    var e = DATA.sstr2_epirank;
    var pools = [e.sstr2_peptides || [], e.peptides || []];
    for (var i = 0; i < pools.length; i++) {
      for (var j = 0; j < pools[i].length; j++) {
        if (pools[i][j].peptide === peptide) return pools[i][j];
      }
    }
    return null;
  }
  function localScore(seq, allele) {
    var hit = lookupLocal(seq);
    var anchor = anchorFitLocal(seq, allele);
    var tcr = tcrBiophysLocal(seq);
    if (hit) {
      var hla = DATA.sstr2_epirank.meta.hla_panel;
      var idx = hla.indexOf(allele);
      return {
        sequence: seq, length: seq.length, allele: allele, method: 'precomputed_mhcflurry_esm2',
        matched_gene: hit.gene, matched_position: hit.start + '-' + hit.end, matched_domain: hit.domain,
        anchor_fit: anchor, tcr_immunogenicity_prob: hit.p_tcr, epirank_score: hit.epirank,
        precomputed_best_allele: hit.best_allele, best_affinity_nm: hit.best_affinity_nm,
        best_presentation_percentile: hit.best_presentation_percentile,
        affinity_nm_selected_allele: idx >= 0 && hit.affinities_nm ? hit.affinities_nm[idx] : null,
        presentation_percentile_selected_allele: idx >= 0 && hit.presentation_percentile ? hit.presentation_percentile[idx] : null,
        hla_promiscuity_fraction: hit.hla_promiscuity_fraction, mouse_identity_pct: hit.mouse_identity_pct,
        note: 'Exact precomputed entry from the bundled atlas.'
      };
    }
    return {
      sequence: seq, length: seq.length, allele: allele, method: 'anchor_pwm_biophysical_fallback',
      anchor_fit: anchor, tcr_immunogenicity_prob: tcr,
      epirank_score: Number((100 * (0.55 * anchor + 0.45 * tcr)).toFixed(1)),
      note: 'Not in the precomputed NET antigen library: allele anchor frequencies plus TCR-contact biophysics.'
    };
  }

  function runScorer() {
    var seq = ($('#scoreSeq').value || '').trim().toUpperCase();
    var allele = $('#scoreAllele').value || 'HLA-A*02:01';
    var box = $('#scorerResult');
    if (!/^[ACDEFGHIKLMNPQRSTVWY]{8,14}$/.test(seq)) {
      box.innerHTML = '<div class="scorer-empty" style="border-color:#F6C7BB;background:#FDECE8;color:#8A2C18">Enter 8 to 14 letters from the standard 20 amino acids.</div>';
      return;
    }
    box.innerHTML = '<div class="scorer-empty">Scoring ' + esc(seq) + ' ...</div>';
    function render(j) { renderScorerResult(j); }
    function fallback() { render(localScore(seq, allele)); }
    if (location.protocol === 'http:' || location.protocol === 'https:') {
      var ctrl = new AbortController();
      var timer = setTimeout(function () { ctrl.abort(); }, 6000);
      fetch('api/score-peptide', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ sequence: seq, allele: allele }), signal: ctrl.signal
      }).then(function (r) { clearTimeout(timer); if (!r.ok) throw new Error('status ' + r.status); return r.json(); })
        .then(render).catch(fallback);
    } else {
      fallback();
    }
  }

  function renderScorerResult(j) {
    var box = $('#scorerResult');
    var score = Number(j.epirank_score || 0);
    var circ = 2 * Math.PI * 50;
    var dash = circ * clamp(score, 0, 100) / 100;
    var methodLabel = j.method === 'precomputed_mhcflurry_esm2' ? 'Precomputed MHCflurry + ESM-2' : 'Anchor PWM + biophysics';
    var bars =
      barRow('Anchor fit (allele)', j.anchor_fit, 1, 'is-amber', fmt(j.anchor_fit, 3)) +
      barRow('ESM-2 TCR probability', j.tcr_immunogenicity_prob, 1, 'is-violet', fmt(j.tcr_immunogenicity_prob, 3)) +
      (j.hla_promiscuity_fraction !== undefined && j.hla_promiscuity_fraction !== null ? barRow('HLA promiscuity (12)', j.hla_promiscuity_fraction, 1, '', fmt(j.hla_promiscuity_fraction, 2)) : '');
    var detail = '';
    if (j.matched_gene) {
      detail += '<div>Matched entry: <b>' + esc(j.matched_gene) + '</b> · residues ' + esc(j.matched_position) + ' · ' + esc((j.matched_domain || '').replace(/_/g, ' ')) + '</div>';
    }
    if (j.best_affinity_nm !== undefined && j.best_affinity_nm !== null) {
      detail += '<div>Best allele <b>' + esc(j.precomputed_best_allele || '') + '</b>: IC50 ' + fmt(j.best_affinity_nm, 2) + ' nM · presentation percentile ' + fmt(j.best_presentation_percentile, 2) + '</div>';
    }
    if (j.affinity_nm_selected_allele !== undefined && j.affinity_nm_selected_allele !== null) {
      detail += '<div>' + esc(j.allele) + ': IC50 ' + fmt(j.affinity_nm_selected_allele, 2) + ' nM · presentation percentile ' + fmt(j.presentation_percentile_selected_allele, 2) + '</div>';
    }
    if (j.mouse_identity_pct !== undefined && j.mouse_identity_pct !== null) {
      detail += '<div>Mouse conservation of this window: <b>' + fmt(j.mouse_identity_pct, 1) + '%</b></div>';
    }
    box.innerHTML =
      '<div class="scorer-grid">' +
        '<div class="gauge-wrap">' +
          '<svg viewBox="0 0 120 120" width="122" height="122" aria-label="EpiRank score gauge">' +
            '<defs><linearGradient id="gg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#0066CC"/><stop offset="1" stop-color="#0E8A8A"/></linearGradient></defs>' +
            '<circle cx="60" cy="60" r="50" fill="none" stroke="#EEF2F7" stroke-width="11"/>' +
            '<circle cx="60" cy="60" r="50" fill="none" stroke="url(#gg)" stroke-width="11" stroke-linecap="round" stroke-dasharray="' + dash.toFixed(1) + ' ' + circ.toFixed(1) + '" transform="rotate(-90 60 60)"/>' +
            '<text x="60" y="58" text-anchor="middle" font-size="25" font-weight="800" fill="#0F172A" font-family="Inter, Segoe UI, sans-serif">' + fmt(score, 1) + '</text>' +
            '<text x="60" y="74" text-anchor="middle" font-size="7.5" letter-spacing="1.2" fill="#64748B" font-family="Inter, Segoe UI, sans-serif">EPIRANK</text>' +
          '</svg>' +
        '</div>' +
        '<div class="score-bars">' +
          '<div class="gauge-cap">' + esc(j.sequence) + ' · ' + esc(j.allele) + '</div>' + bars +
        '</div>' +
      '</div>' +
      '<div class="score-meta">' + detail + '</div>' +
      '<div class="score-meta"><b>In plain words:</b> ' + esc(plainScorerText(j)) + '</div>' +
      '<span class="badge method-badge ' + (j.method === 'precomputed_mhcflurry_esm2' ? 'badge-strict' : 'badge-role') + '">' + esc(methodLabel) + '</span>' +
      '<div class="score-meta">' + esc(j.note || '') + '</div>';
  }

  // ================================================================== INIT
  function bindGlobal() {
    $$('#mainTabs .tab').forEach(function (b) { b.addEventListener('click', function () { setView(b.dataset.view); }); });
    $$('#lensButtons .lens').forEach(function (b) { b.addEventListener('click', function () { applyLens(b.dataset.lens); }); });
    $('#clearLens').addEventListener('click', clearLens);
    $('#drawerClose').addEventListener('click', closeDrawer);
    $('#drawerBackdrop').addEventListener('click', closeDrawer);
    document.addEventListener('keydown', function (ev) { if (ev.key === 'Escape') { closeDrawer(); if (tourIdx >= 0) stopTour(); } });
    // education layer: glossary terms, glossary button, tour, primer question buttons
    document.addEventListener('click', function (ev) {
      var t = ev.target && ev.target.closest ? ev.target.closest('.term') : null;
      if (t) { ev.preventDefault(); openGlossary(t.dataset.term); }
    });
    var gb = $('#glossaryBtn');
    if (gb) gb.addEventListener('click', function () { openGlossary(''); });
    var gb2 = $('#glossaryBtn2');
    if (gb2) gb2.addEventListener('click', function () { openGlossary(''); });
    var ts = $('#tourStart');
    if (ts) ts.addEventListener('click', startTour);
    var ts2 = $('#tourStart2');
    if (ts2) ts2.addEventListener('click', startTour);
    var tn = $('#tourNext');
    if (tn) tn.addEventListener('click', function () { tourGo(tourIdx + 1); });
    var tp = $('#tourPrev');
    if (tp) tp.addEventListener('click', function () { tourGo(tourIdx - 1); });
    var te = $('#tourExit');
    if (te) te.addEventListener('click', stopTour);
    $$('[data-goto-view]').forEach(function (b) {
      b.addEventListener('click', function () { setView(b.dataset.gotoView); });
    });
  }

  function showLoadError(err) {
    var el = document.createElement('div');
    el.className = 'load-error';
    el.innerHTML = '<b>Could not load the atlas data.</b> ' + esc(err && err.message ? err.message : String(err)) +
      '<br>Serve this folder over HTTP (python -m http.server) or make sure web/data/bundle.js exists.';
    var main = document.querySelector('main');
    if (main) main.insertBefore(el, main.firstChild);
  }

  function init() {
    loadData().then(function () {
      bindGlobal();
      renderKpis();
      setView('surfaceome', { noScroll: true });
      applyLens(1, true);
    }).catch(showLoadError);
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
})();
