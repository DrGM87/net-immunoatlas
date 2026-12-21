"""NET-ImmunoAtlas data + model pipeline (Modal).

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Three isolated functions share one Modal Volume:
  A. build_expression_and_bridge()   CPU   GEP-NET + GTEx + RIP1-Tag2 + UniProt topology
  B. train_esm2_tcell_head()         L4    IEDB Class-I T-cell benchmark + ESM-2 (650M) head
  C. score_mhcflurry_and_finalize()  CPU   MHCflurry 2.1.2 presentation scoring + final JSONs

Run:  modal run modal_pipeline.py
"""
from __future__ import annotations

import gzip
import io
import json
import math
import os
import re
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path

import modal

AUTHOR = "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87"
APP_NAME = "net-immunoatlas"

app = modal.App(APP_NAME)
vol = modal.Volume.from_name("net-immunoatlas-vol", create_if_missing=True)

# ---------------------------------------------------------------------------
# Curated gene / ortholog panel (hardcoded as specified in the blueprint)
# (Human_Sym, Mouse_Sym, Human_UniProt, Mouse_UniProt, Role_Category)
# ---------------------------------------------------------------------------
GENE_PANEL = [
    ("SSTR2",   "Sstr2",   "P30874", "P30875", "CAR_Target"),
    ("SSTR5",   "Sstr5",   "P35346", "O08858", "CAR_Target"),
    ("DLL3",    "Dll3",    "Q9NYJ7", "O88516", "CAR_Target"),
    ("CDH17",   "Cdh17",   "Q12864", "Q9R100", "CAR_Target"),
    ("NCAM1",   "Ncam1",   "P13591", "P13595", "CAR_Target"),
    ("CD276",   "Cd276",   "Q5ZPR3", "Q8VE98", "CAR_Target"),
    ("SEZ6",    "Sez6",    "Q53EL9", "Q7TSK2", "CAR_Target"),
    ("GPC2",    "Gpc2",    "Q8N158", "Q8BKV1", "CAR_Target"),
    ("GPC3",    "Gpc3",    "P51654", "Q8CFZ4", "CAR_Target"),
    ("L1CAM",   "L1cam",   "P32004", "P11627", "CAR_Target"),
    ("TACSTD2", "Tacstd2", "P09758", "Q8BGV3", "CAR_Target"),
    ("CEACAM5", "Ceacam1", "P06731", "P31809", "CAR_Target"),
    ("EPHA2",   "Epha2",   "P29317", "Q03145", "CAR_Target"),
    ("ROR1",    "Ror1",    "Q01973", "Q9Z139", "CAR_Target"),
    ("FOLH1",   "Folh1",   "Q04609", "O35409", "CAR_Target"),
    ("GFRA4",   "Gfra4",   "Q9GZZ7", "Q9JJT2", "CAR_Target"),
    ("PVR",     "Pvr",     "P15151", "Q8K094", "NK_Ligand"),
    ("NECTIN2", "Nectin2", "Q92692", "P32507", "NK_Ligand"),
    ("MICA",    "Raet1e",  "Q29983", "Q9CZQ6", "NK_Ligand"),
    ("MICB",    "H60a",    "Q29980", "O89090", "NK_Ligand"),
    ("ULBP1",   "Ulbp1",   "Q9BZM6", "Q8K2T7", "NK_Ligand"),
    ("HLA-E",   "H2-T23",  "P13747", "P06339", "NK_Checkpoint"),
    ("CD47",    "Cd47",    "Q08722", "Q61735", "NK_Checkpoint"),
    ("TGFB1",   "Tgfb1",   "P01137", "P04202", "TIME_Suppressor"),
    ("IL15",    "Il15",    "P40933", "P48346", "Cytokine_Armoring"),
    ("SYP",     "Syp",     "P08247", "Q62277", "NET_Marker"),
    ("CHGA",    "Chga",    "P10645", "P26339", "NET_Marker"),
    ("INSM1",   "Insm1",   "Q01101", "Q63934", "NET_Marker"),
]
HUMAN_SYMBOLS = [r[0] for r in GENE_PANEL]
MOUSE_SYMBOLS = [r[1] for r in GENE_PANEL]
ACC_TO_HUMAN = {r[2]: r[0] for r in GENE_PANEL}

# 12 representative global HLA class-I supertypes
HLA_PANEL = [
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*11:01",
    "HLA-A*24:02", "HLA-B*07:02", "HLA-B*08:01", "HLA-B*15:01",
    "HLA-B*27:05", "HLA-B*35:01", "HLA-B*40:01", "HLA-C*07:02",
]

# GTEx v10 tissue column names (underscore style)
TIER1_VITAL = [
    "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Lung", "Liver",
    "Kidney_Cortex", "Brain_Cortex", "Brain_Cerebellum", "Whole_Blood",
    "Artery_Aorta",
]
TIER2_REF = [
    "Pancreas", "Small_Intestine_Terminal_Ileum", "Colon_Transverse",
    "Stomach", "Pituitary", "Adrenal_Gland", "Skin_Sun_Exposed_Lower_leg",
]

URLS = {
    "gtex": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
    "gse98894_raw": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98894/suppl/GSE98894_RAW.tar",
    "gse98894_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98894/matrix/GSE98894_series_matrix.txt.gz",
    "gene_info": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "gse118014": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118014/suppl/GSE118014_PanNETs_log2TPM_33_RSEM_STAR_Process_Samples.txt.gz",
    "gse73514_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73514/matrix/GSE73514_series_matrix.txt.gz",
    "gpl6246": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz",
    "gse73339_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73339/matrix/GSE73339_series_matrix.txt.gz",
    "gpl6244": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
}

SSTR2_DOMAIN_NAMES = ["ECD1", "ECL1", "ECL2", "ECL3"]


# ---------------------------------------------------------------------------
# Modal images (explicit image= on every @app.function)
# ---------------------------------------------------------------------------
cpu_bio_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "pandas==2.2.3", "numpy==1.26.4", "scipy==1.14.1",
        "requests==2.32.3", "biopython==1.84",
    )
)

esm_gpu_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "torch==2.4.1", "transformers==4.45.2", "scikit-learn==1.5.2",
        "lightgbm==4.5.0", "pandas==2.2.3", "numpy==1.26.4",
        "requests==2.32.3", "joblib==1.4.2", "pyarrow==15.0.2",
    )
)

mhc_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "tensorflow==2.15.1", "mhcflurry==2.1.2", "pandas==2.2.3",
        "numpy==1.26.4", "pyarrow==15.0.2", "scikit-learn==1.3.2",
    )
    .run_commands(
        "mhcflurry-downloads fetch models_class1",
        "mhcflurry-downloads fetch models_class1_presentation",
    )
)


# ---------------------------------------------------------------------------
# Shared helpers (stdlib only at module level)
# ---------------------------------------------------------------------------
def _download(url: str, dest: Path, retries: int = 4, headers: dict | None = None) -> Path:
    import requests

    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err = None
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=(30, 600), headers=headers) as r:
                r.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        if chunk:
                            fh.write(chunk)
            os.replace(tmp, dest)
            return dest
        except Exception as e:  # noqa: BLE001
            last_err = e
            time.sleep(2 + 3 * attempt)
    raise RuntimeError(f"download failed: {url}: {last_err}")


def _parse_series_header(path: Path) -> dict:
    """Return {!Sample_key: [[values per sample], ...]} from a series matrix."""
    rows: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key = parts[0]
                vals = [v.strip().strip('"') for v in parts[1:]]
                rows.setdefault(key, []).append(vals)
    return rows


def _parse_series_table(path: Path):
    """Parse the expression table block of a GEO series matrix into a DataFrame."""
    import pandas as pd

    with gzip.open(path, "rt", errors="replace") as fh:
        lines = fh.readlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin")) + 1
    end = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    text = "".join(lines[start:end])
    df = pd.read_csv(io.StringIO(text), sep="\t", index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    return df


def _gene_stats(vals) -> dict:
    import numpy as np

    v = np.asarray([x for x in vals if x is not None and np.isfinite(x)], dtype=float)
    if v.size == 0:
        return {"n": 0, "median": None, "p25": None, "p75": None, "mean": None, "pct_positive": None}
    return {
        "n": int(v.size),
        "median": round(float(np.median(v)), 4),
        "p25": round(float(np.percentile(v, 25)), 4),
        "p75": round(float(np.percentile(v, 75)), 4),
        "mean": round(float(v.mean()), 4),
        "pct_positive": round(float(100.0 * np.mean(v > 3.0)), 2),
    }


def _extract_topology(rec: dict) -> dict:
    """Topology of one UniProt record.

    Primary ectodomain = concatenation of Topological domain segments described
    as Extracellular. Fallback (only when no topological domain annotation is
    present at all) = mature Chain region, truncated before the first
    Transmembrane helix, and only for proteins with a membrane/secreted keyword
    or a Transmembrane feature. This avoids labelling nuclear proteins as
    extracellular.
    """
    seq = rec["sequence"]["value"]
    L = len(seq)
    ext, cyto, tm = [], [], []
    for f in rec.get("features", []):
        t = f.get("type")
        loc = f.get("location", {})
        try:
            s = int(loc["start"]["value"])
            e = int(loc["end"]["value"])
        except Exception:  # noqa: BLE001
            continue
        if t == "Topological domain":
            d = (f.get("description") or "").lower()
            if d.startswith("extracellular"):
                ext.append((s, e))
            elif d.startswith("cytoplasmic"):
                cyto.append((s, e))
        elif t == "Transmembrane":
            tm.append((s, e))
    keywords = [k.get("name", "") for k in rec.get("keywords", [])]

    segs = list(ext)
    source = "topological_domain" if ext else "none"
    if not segs and not ext and not cyto:
        chain = None
        for f in rec.get("features", []):
            if f.get("type") == "Chain":
                try:
                    chain = (int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"]))
                except Exception:  # noqa: BLE001
                    chain = None
                break
        memb_kw = any(k in ("Secreted", "Cell membrane", "Membrane", "GPI-anchor") for k in keywords)
        if chain and (tm or memb_kw):
            cs, ce = chain
            ce_eff = min(ce, min(s for s, _ in tm) - 1) if tm else ce
            if ce_eff >= cs:
                segs = [(cs, ce_eff)]
                source = "mature_chain_fallback"

    ec_seq = "".join(seq[s - 1:e] for s, e in segs)

    cls = ["Cytoplasmic"] * L
    for s, e in tm:
        for p in range(max(1, s), min(L, e) + 1):
            cls[p - 1] = "Transmembrane"
    for s, e in cyto:
        for p in range(max(1, s), min(L, e) + 1):
            cls[p - 1] = "Cytoplasmic"
    for s, e in segs:
        for p in range(max(1, s), min(L, e) + 1):
            cls[p - 1] = "Extracellular"
    for s, e in segs:
        for p in range(max(1, s - 5), min(L, e + 5) + 1):
            if cls[p - 1] != "Extracellular":
                cls[p - 1] = "Juxtamembrane"

    return {
        "seq": seq,
        "length": L,
        "ext_segments": segs,
        "cyto_segments": cyto,
        "tm_segments": tm,
        "ectodomain_seq": ec_seq,
        "ectodomain_len": len(ec_seq),
        "ectodomain_source": source,
        "residue_classes": cls,
        "keywords": keywords,
    }


def _align_identity_pct(a: str, b: str):
    """Exact global alignment percent identity over alignment columns (BLOSUM62)."""
    if not a or not b:
        return None
    from Bio import Align
    from Bio.Align import substitution_matrices

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aln = aligner.align(a, b)[0]
    s1, s2 = str(aln[0]), str(aln[1])
    ident = sum(1 for x, y in zip(s1, s2) if x == y and x != "-")
    return round(100.0 * ident / max(len(s1), 1), 2)


def _positional_identity_pct(a: str, b: str):
    if not a or not b or len(a) != len(b):
        return None
    ident = sum(1 for x, y in zip(a, b) if x == y)
    return round(100.0 * ident / len(a), 2)


# ===========================================================================
# FUNCTION A: expression + cross-species bridge + UniProt topology (CPU)
# ===========================================================================
@app.function(image=cpu_bio_image, volumes={"/vol": vol}, cpu=4.0, memory=8192, timeout=2400)
def build_expression_and_bridge():
    import numpy as np
    import pandas as pd
    import requests
    from scipy.stats import spearmanr

    t0 = time.time()
    vol.reload()
    raw = Path("/vol/raw")
    raw.mkdir(parents=True, exist_ok=True)
    utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # ---------------- 1. UniProt topology (all 56 accessions) ----------------
    uni_dir = raw / "uniprot"
    uni_dir.mkdir(exist_ok=True)
    topo = {"human": {}, "mouse": {}}
    for sym, msym, hacc, macc, role in GENE_PANEL:
        for kind, acc in (("human", hacc), ("mouse", macc)):
            path = uni_dir / f"{acc}.json"
            if not path.exists():
                _download(
                    f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                    path,
                    headers={"User-Agent": "net-immunoatlas/1.0"},
                )
            rec = json.loads(path.read_text(encoding="utf-8"))
            topo[kind][sym] = _extract_topology(rec)
    print("UniProt topology loaded for", len(topo["human"]), "human /", len(topo["mouse"]), "mouse", flush=True)

    # ---------------- 2. GTEx v10 median TPM (68 tissues) ----------------
    gtex_path = _download(URLS["gtex"], raw / "gtex_median_tpm.gct.gz")
    gtex = pd.read_csv(gtex_path, sep="\t", skiprows=2)
    tissue_cols = [c for c in gtex.columns if c not in ("Name", "Description")]
    gtex = gtex.dropna(subset=["Description"]).copy()
    for c in tissue_cols:
        gtex[c] = pd.to_numeric(gtex[c], errors="coerce").fillna(0.0)
    gtex["_maxval"] = gtex[tissue_cols].max(axis=1)
    gtex = gtex.sort_values("_maxval", ascending=False).drop_duplicates("Description", keep="first").set_index("Description")
    gtex_log2 = np.log2(gtex[tissue_cols].astype(float) + 1.0)
    tier1_present = [t for t in TIER1_VITAL if t in tissue_cols]
    tier2_present = [t for t in TIER2_REF if t in tissue_cols]
    print("GTEx tissues:", len(tissue_cols), "tier1 present:", len(tier1_present), "tier2 present:", len(tier2_present), flush=True)

    # ---------------- 3. GSE98894 human GEP-NET (n=212) ----------------
    gse_raw = _download(URLS["gse98894_raw"], raw / "GSE98894_RAW.tar")
    gse_mat = _download(URLS["gse98894_matrix"], raw / "GSE98894_series_matrix.txt.gz")
    gene_info = _download(URLS["gene_info"], raw / "Homo_sapiens.gene_info.gz")

    panel_syms = set(HUMAN_SYMBOLS)
    entrez_to_symbol = {}
    with gzip.open(gene_info, "rt", errors="replace") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            if len(p) > 2 and p[2] in panel_syms:
                entrez_to_symbol[p[1]] = p[2]
    symbol_to_entrez = {v: k for k, v in entrez_to_symbol.items()}

    hdr = _parse_series_header(gse_mat)
    gsms = hdr["!Sample_geo_accession"][0]
    titles = hdr.get("!Sample_title", [[""] * len(gsms)])[0]
    chars = hdr.get("!Sample_characteristics_ch1", [])
    sample_meta = {}
    for i, gsm in enumerate(gsms):
        kv = {}
        for row in chars:
            if i < len(row):
                k, _, v = row[i].partition(":")
                kv[k.strip().lower()] = v.strip()
        origin = kv.get("origin", "")
        subtype = {"pancreas": "PanNET", "small intestine": "siNET", "rectum": "rNET"}.get(origin.strip().lower(), "Other")
        lesion = kv.get("type", "")
        status = "Primary" if lesion.strip().lower().startswith("primary") else "Metastasis"
        sample_meta[gsm] = {
            "subtype": subtype, "origin": origin, "lesion_type": lesion,
            "status": status, "title": titles[i] if i < len(titles) else "",
        }

    sample_vals = {}
    with tarfile.open(gse_raw) as tf:
        members = [m for m in tf.getmembers() if m.name.endswith(".txt.gz")]
        for k, m in enumerate(members):
            gsm = m.name.split("_")[0]
            txt = gzip.decompress(tf.extractfile(m).read()).decode("utf-8", errors="replace")
            df = pd.read_csv(io.StringIO(txt), sep="\t")
            cols = list(df.columns)
            gid = df[cols[0]].astype(str)
            cnt = pd.to_numeric(df[cols[1]], errors="coerce").fillna(0.0)
            total = float(cnt.sum())
            lut = dict(zip(gid, cnt))
            arr = np.zeros(len(HUMAN_SYMBOLS), dtype=float)
            for j, g in enumerate(HUMAN_SYMBOLS):
                ev = symbol_to_entrez.get(g)
                c = float(lut.get(ev, 0.0)) if ev else 0.0
                cpm = (c / total * 1e6) if total > 0 else 0.0
                arr[j] = math.log2(cpm + 1.0)
            sample_vals[gsm] = arr
            if k % 50 == 0:
                print("GSE98894 parsed", k, "/", len(members), flush=True)

    X = pd.DataFrame.from_dict(sample_vals, orient="index", columns=HUMAN_SYMBOLS)
    X.index.name = "gsm"
    meta_df = pd.DataFrame.from_dict(sample_meta, orient="index")
    meta_df.index.name = "gsm"
    X = X.join(meta_df[["subtype", "status", "lesion_type"]])

    def cohort_stats(sub):
        out = {}
        for g in HUMAN_SYMBOLS:
            out[g] = _gene_stats(sub[g].astype(float).values) if g in sub.columns else _gene_stats([])
        return out

    cohorts = {}
    for st in ("PanNET", "siNET", "rNET"):
        sub = X[X["subtype"] == st]
        cohorts[st] = {"n": int(len(sub)), "stats": cohort_stats(sub)}
        print("cohort", st, len(sub), flush=True)
    cohorts["GEP_NET_ALL"] = {"n": int(len(X)), "stats": cohort_stats(X)}
    pannet_primary = X[(X["subtype"] == "PanNET") & (X["status"] == "Primary")]
    pannet_met = X[(X["subtype"] == "PanNET") & (X["status"] == "Metastasis")]
    cohorts["PanNET_Primary"] = {"n": int(len(pannet_primary)), "stats": cohort_stats(pannet_primary)}
    cohorts["PanNET_Metastasis"] = {"n": int(len(pannet_met)), "stats": cohort_stats(pannet_met)}

    # ---------------- 4. GSE118014 PanNET validation (n=33) ----------------
    g118_path = _download(URLS["gse118014"], raw / "GSE118014_PanNETs_log2TPM_33.txt.gz")
    g118 = pd.read_csv(g118_path, sep="\t")
    gene_col = g118.columns[0]
    g118_cols = [c for c in g118.columns[1:]]
    g118["_sym"] = g118[gene_col].astype(str).str.strip().str.upper()
    # legacy symbol alias used by the GSE118014 matrix
    g118.loc[g118["_sym"] == "PVRL2", "_sym"] = "NECTIN2"
    g118 = g118.groupby("_sym")[g118_cols].mean()
    g118_stats = {}
    for g in HUMAN_SYMBOLS:
        if g in g118.index:
            g118_stats[g] = _gene_stats(g118.loc[g].astype(float).values)
        else:
            g118_stats[g] = _gene_stats([])
    n_g118 = len(g118_cols)
    # replication: Spearman across the 28 panel genes (GSE98894 PanNET median vs GSE118014 median)
    rep_x, rep_y, rep_genes = [], [], []
    for g in HUMAN_SYMBOLS:
        a = cohorts["PanNET"]["stats"][g]["median"]
        b = g118_stats[g]["median"]
        if a is not None and b is not None:
            rep_x.append(a)
            rep_y.append(b)
            rep_genes.append(g)
    rho, pval = spearmanr(rep_x, rep_y)
    replication = {
        "spearman_rho": round(float(rho), 4),
        "p_value": float(f"{pval:.3e}"),
        "n_genes": len(rep_genes),
        "genes": rep_genes,
    }
    print("GSE118014 n=", n_g118, "spearman rho=", replication["spearman_rho"], flush=True)

    # ---------------- 5. CAR-NK Therapeutic Window Score ----------------
    # window_norm = clip(raw_window / 6.0, 0, 1); TWS = 100*(0.6*window_norm + 0.3*pct_pos/100 + 0.1*has_ectodomain)
    def risk_flag(max_t1):
        if max_t1 is None:
            return "UNKNOWN"
        if max_t1 > 4.5:
            return "HIGH_OFF_TUMOR_RISK"
        if max_t1 > 2.5:
            return "MODERATE_CAUTION"
        return "CLEAN_VITAL_WINDOW"

    genes_out = []
    for sym, msym, hacc, macc, role in GENE_PANEL:
        tp_h = topo["human"][sym]
        tumor = {}
        for st in ("PanNET", "siNET", "rNET"):
            tumor[st] = dict(cohorts[st]["stats"][sym])
            tumor[st]["n_cohort"] = cohorts[st]["n"]
        tumor["GSE118014"] = dict(g118_stats[sym])
        tumor["GSE118014"]["n_cohort"] = n_g118
        tumor["PanNET_Primary"] = dict(cohorts["PanNET_Primary"]["stats"][sym])
        tumor["PanNET_Metastasis"] = dict(cohorts["PanNET_Metastasis"]["stats"][sym])

        t1_vals = {}
        for t in tier1_present:
            s2 = float(gtex_log2.at[sym, t]) if sym in gtex_log2.index else 0.0
            t1_vals[t] = round(s2, 4)
        t2_vals = {}
        for t in tier2_present:
            s2 = float(gtex_log2.at[sym, t]) if sym in gtex_log2.index else 0.0
            t2_vals[t] = round(s2, 4)
        max_t1 = max(t1_vals.values()) if t1_vals else None
        max_t1_tissue = max(t1_vals, key=t1_vals.get) if t1_vals else None
        mean_t1 = float(np.mean(list(t1_vals.values()))) if t1_vals else None

        has_ec = tp_h["ectodomain_source"] != "none"
        tws = {}
        for st in ("PanNET", "siNET", "rNET", "GSE118014"):
            med = tumor[st]["median"]
            pct = tumor[st]["pct_positive"]
            if med is None or max_t1 is None:
                tws[st] = {"score": None, "raw_window": None, "window_norm": None,
                           "pct_positive_norm": None, "has_ectodomain": has_ec,
                           "risk_flag": risk_flag(max_t1)}
                continue
            raw_window = med - 1.25 * max_t1 - 0.35 * mean_t1
            window_norm = float(np.clip(raw_window / 6.0, 0.0, 1.0))
            pct_norm = float(np.clip((pct or 0.0) / 100.0, 0.0, 1.0))
            tws_score = round(100.0 * (0.60 * window_norm + 0.30 * pct_norm + 0.10 * (1.0 if has_ec else 0.0)), 2)
            tws[st] = {
                "score": tws_score,
                "raw_window": round(float(raw_window), 4),
                "window_norm": round(window_norm, 4),
                "pct_positive_norm": round(pct_norm, 4),
                "has_ectodomain": has_ec,
                "risk_flag": risk_flag(max_t1),
            }

        rec = {
            "symbol": sym, "mouse_symbol": msym, "uniprot_human": hacc, "uniprot_mouse": macc,
            "role": role,
            "human_protein_len": tp_h["length"],
            "has_ectodomain": has_ec,
            "ectodomain_len": tp_h["ectodomain_len"],
            "ectodomain_source": tp_h["ectodomain_source"],
            "ectodomain_segments": [list(x) for x in tp_h["ext_segments"]],
            "tm_segments": [list(x) for x in tp_h["tm_segments"]],
            "tumor": tumor,
            "gtex": {
                "max_tier1": round(max_t1, 4) if max_t1 is not None else None,
                "max_tier1_tissue": max_t1_tissue,
                "mean_tier1": round(mean_t1, 4) if mean_t1 is not None else None,
                "tier1": t1_vals,
                "tier2": t2_vals,
            },
            "tws": tws,
            "risk_flag": risk_flag(max_t1),
            "replication": {"spearman_rho": replication["spearman_rho"]},
        }
        genes_out.append(rec)

    gtex_matrix = {}
    for g in HUMAN_SYMBOLS:
        if g in gtex_log2.index:
            gtex_matrix[g] = [round(float(v), 3) for v in gtex_log2.loc[g, tissue_cols].values]
        else:
            gtex_matrix[g] = [0.0] * len(tissue_cols)

    surfaceome = {
        "meta": {
            "title": "NET-ImmunoAtlas Surfaceome Safety and First-In-Human Window",
            "author": AUTHOR,
            "generated_utc": utc,
            "cohort_n": {
                "PanNET_GSE98894": cohorts["PanNET"]["n"],
                "siNET_GSE98894": cohorts["siNET"]["n"],
                "rNET_GSE98894": cohorts["rNET"]["n"],
                "GEP_NET_ALL_GSE98894": cohorts["GEP_NET_ALL"]["n"],
                "GSE118014_PanNET": n_g118,
                "GTEx_v10_tissues": len(tissue_cols),
                "GTEx_tier1_vital": len(tier1_present),
            },
            "thresholds": {
                "high_off_tumor_log2tpm1": 4.5,
                "moderate_log2tpm1": 2.5,
                "pct_positive_log2_gt": 3.0,
                "tws_formula": "TWS = 100 * (0.60*window_norm + 0.30*pct_positive/100 + 0.10*has_ectodomain); window_norm = clip(RawWindow/6, 0, 1); RawWindow = MedianTumor - 1.25*maxTier1 - 0.35*meanTier1",
                "tier1_vital_tissues": tier1_present,
                "tier2_reference_tissues": tier2_present,
                "normalization_note": "GSE98894: log2(CPM+1); GSE118014: log2(TPM+1) as deposited; GTEx v10: log2(median TPM+1). Positive threshold 3.0 on the log2 scale.",
            },
            "sources": {
                "GSE98894": "Alvarez and Califano, Nat Genet 2018, GEP-NET RNA-seq raw counts (n=212)",
                "GSE118014": "PanNET RNA-seq log2 TPM, 33 tumours (MEN1/DAXX/ATRX annotated)",
                "GTEx_v10": "GTEx v10 median TPM, 68 tissues",
                "UniProt": "UniProtKB REST topology and sequence records",
            },
            "replication": replication,
        },
        "genes": genes_out,
        "gtex_tissues": tissue_cols,
        "gtex_log2_matrix": gtex_matrix,
        "cohort_summary": {
            "GSE98894_subtype_counts": {st: cohorts[st]["n"] for st in ("PanNET", "siNET", "rNET")},
            "GSE98894_lesion_counts": {k: int(v) for k, v in meta_df["lesion_type"].value_counts().items()},
            "GSE98894_status_counts": {k: int(v) for k, v in meta_df["status"].value_counts().items()},
            "GSE118014_n": n_g118,
        },
    }
    Path("/vol/surfaceome_safety.json").write_text(json.dumps(surfaceome, separators=(",", ":")), encoding="utf-8")
    print("wrote surfaceome_safety.json", Path("/vol/surfaceome_safety.json").stat().st_size, flush=True)

    # ---------------- 6. Murine RIP1-Tag2 (GSE73514) + human progression (GSE73339) ----------------
    m_path = _download(URLS["gse73514_matrix"], raw / "GSE73514_series_matrix.txt.gz")
    m_annot_path = _download(URLS["gpl6246"], raw / "GPL6246.annot.gz")
    h_path = _download(URLS["gse73339_matrix"], raw / "GSE73339_series_matrix.txt.gz")
    h_annot_path = _download(URLS["gpl6244"], raw / "GPL6244.annot.gz")

    def load_annot(path):
        lut = {}
        with gzip.open(path, "rt", errors="replace") as fh:
            header = None
            for line in fh:
                if header is None:
                    if line.startswith("ID\t"):
                        header = line.rstrip("\n").split("\t")
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3 or not p[0]:
                    continue
                sym = p[2].split("///")[0].strip()
                if sym:
                    lut[p[0]] = sym
        return lut

    def gene_matrix(expr_df, annot_lut, symbols):
        # expr_df: probes x samples (log2). choose the probe with highest mean per gene
        mean = expr_df.mean(axis=1)
        best = {}
        for probe in expr_df.index:
            sym = annot_lut.get(str(probe))
            if sym in symbols:
                if sym not in best or mean[probe] > mean[best[sym]]:
                    best[sym] = probe
        out = {}
        for sym in symbols:
            if sym in best:
                out[sym] = expr_df.loc[best[sym]].astype(float).values
            else:
                out[sym] = None
        return out, {s: best.get(s) for s in symbols}

    STAGE_MAP = {
        "Normal Islet": "Normal Islet",
        "Hyperplastic Islet": "Hyperplastic Islet",
        "Angiogenic Islet": "Angiogenic Islet",
        "Islet Tumor": "Insulinoma Tumor",
        "Met-like primary": "Met-Like Primary / Liver Met",
        "Liver Metastases": "Met-Like Primary / Liver Met",
    }
    STAGES = ["Normal Islet", "Hyperplastic Islet", "Angiogenic Islet", "Insulinoma Tumor", "Met-Like Primary / Liver Met"]

    mh = _parse_series_header(m_path)
    m_gsms = mh["!Sample_geo_accession"][0]
    m_chars = mh.get("!Sample_characteristics_ch1", [])
    m_tissue = {}
    for i, gsm in enumerate(m_gsms):
        tis = ""
        for row in m_chars:
            if i < len(row) and row[i].lower().startswith("tissue:"):
                tis = row[i].split(":", 1)[1].strip()
                break
        m_tissue[gsm] = tis
    m_expr = _parse_series_table(m_path)
    m_lut = load_annot(m_annot_path)
    m_by_gene, m_probes = gene_matrix(m_expr, m_lut, set(MOUSE_SYMBOLS))

    def stage_arrays(tissue_map, expr_gsms, by_gene):
        stage_samples = {s: [g for g in expr_gsms if STAGE_MAP.get(tissue_map.get(g, "")) == s] for s in STAGES}
        stage_detail = {}
        for label in ("Normal Islet", "Hyperplastic Islet", "Angiogenic Islet", "Islet Tumor", "Met-like primary", "Liver Metastases"):
            stage_detail[label] = [g for g in expr_gsms if tissue_map.get(g, "") == label]
        return stage_samples, stage_detail

    m_stage_samples, m_stage_detail = stage_arrays(m_tissue, list(m_expr.columns), m_by_gene)
    print("RIP1-Tag2 stage counts:", {s: len(v) for s, v in m_stage_samples.items()}, flush=True)

    # GSE73339 is annotated in GEO as Homo sapiens (GPL6244, human Gene 1.0 ST), not murine.
    hh = _parse_series_header(h_path)
    h_gsms = hh["!Sample_geo_accession"][0]
    h_titles = hh.get("!Sample_title", [[""] * len(h_gsms)])[0]
    h_expr = _parse_series_table(h_path)
    h_lut = load_annot(h_annot_path)
    h_by_gene, h_probes = gene_matrix(h_expr, h_lut, set(HUMAN_SYMBOLS))
    title_by_gsm = {g: h_titles[i] for i, g in enumerate(h_gsms)}
    prim_gsms = [g for g in h_expr.columns if "_prim_" in title_by_gsm.get(g, "")]
    met_gsms = [g for g in h_expr.columns if g not in prim_gsms]
    print("GSE73339 human primary", len(prim_gsms), "metastasis", len(met_gsms), flush=True)

    def med_of(vals_idx, arr):
        if arr is None:
            return None
        v = np.asarray([arr[i] for i in vals_idx], dtype=float)
        v = v[np.isfinite(v)]
        return round(float(np.median(v)), 4) if v.size else None

    h_col_idx = {g: i for i, g in enumerate(h_expr.columns)}
    m_col_idx = {g: i for i, g in enumerate(m_expr.columns)}

    bridge_genes = []
    sstr2_domains = []
    for sym, msym, hacc, macc, role in GENE_PANEL:
        tp_h = topo["human"][sym]
        tp_m = topo["mouse"][sym]
        # stage medians in mouse
        stage_med = {}
        stage_vals = {}
        for st in STAGES:
            crit = {"Normal Islet": "Normal Islet", "Hyperplastic Islet": "Hyperplastic Islet",
                    "Angiogenic Islet": "Angiogenic Islet", "Insulinoma Tumor": "Islet Tumor",
                    "Met-Like Primary / Liver Met": "Met-like primary"}[st]
            if st == "Met-Like Primary / Liver Met":
                idxs = [m_col_idx[g] for g in m_expr.columns if m_tissue.get(g) in ("Met-like primary", "Liver Metastases")]
            else:
                idxs = [m_col_idx[g] for g in m_expr.columns if m_tissue.get(g) == crit]
            vals = []
            if m_by_gene.get(msym) is not None and idxs:
                vals = [float(m_by_gene[msym][i]) for i in idxs]
            stage_vals[st] = [round(v, 3) for v in vals]
            stage_med[st] = round(float(np.median(vals)), 4) if vals else None
        tumor_vs_normal = None
        if stage_med.get("Insulinoma Tumor") is not None and stage_med.get("Normal Islet") is not None:
            tumor_vs_normal = round(stage_med["Insulinoma Tumor"] - stage_med["Normal Islet"], 4)

        ec_ident = _align_identity_pct(tp_h["ectodomain_seq"], tp_m["ectodomain_seq"]) if (tp_h["ectodomain_seq"] and tp_m["ectodomain_seq"]) else None
        expressed_mouse = stage_med.get("Insulinoma Tumor") is not None and stage_med["Insulinoma Tumor"] > 5.0
        pan = next(g for g in genes_out if g["symbol"] == sym)
        expressed_human = (pan["tumor"]["PanNET"]["pct_positive"] or 0) >= 25.0

        if role == "CAR_Target":
            if ec_ident is not None and ec_ident >= 85.0 and expressed_mouse:
                verdict = "Cross-Reactive scFv Candidate"
            elif expressed_mouse and expressed_human and (ec_ident is not None and ec_ident < 85.0):
                verdict = "Requires Murine Surrogate scFv"
            elif expressed_mouse and expressed_human and ec_ident is None:
                verdict = "Requires Murine Surrogate scFv"
            else:
                verdict = "NSG Human Xenograft Only (Absent/Divergent in RIP1-Tag2)"
        else:
            verdict = "Reference (not a CAR target)"

        # SSTR2 domain-level identity (same coordinate frame in human and mouse)
        if sym == "SSTR2":
            dom_names = SSTR2_DOMAIN_NAMES if len(tp_h["ext_segments"]) == len(SSTR2_DOMAIN_NAMES) else [f"ECD_{i+1}" for i in range(len(tp_h["ext_segments"]))]
            for nm, (s, e) in zip(dom_names, tp_h["ext_segments"]):
                hs = tp_h["seq"][s - 1:e]
                ms = tp_m["seq"][s - 1:e] if len(tp_m["seq"]) >= e else ""
                ident = _positional_identity_pct(hs, ms) if ms else None
                sstr2_domains.append({
                    "name": nm, "start": s, "end": e,
                    "human_seq": hs, "mouse_seq": ms,
                    "identity_pct": ident,
                    "identical": bool(ident == 100.0),
                })

        bridge_genes.append({
            "symbol": sym, "mouse_symbol": msym, "uniprot_human": hacc, "uniprot_mouse": macc, "role": role,
            "human_len": tp_h["length"], "mouse_len": tp_m["length"],
            "ectodomain_len_human": tp_h["ectodomain_len"], "ectodomain_len_mouse": tp_m["ectodomain_len"],
            "ectodomain_source_human": tp_h["ectodomain_source"], "ectodomain_source_mouse": tp_m["ectodomain_source"],
            "ectodomain_identity_pct": ec_ident,
            "stage_median": stage_med,
            "stage_values": stage_vals,
            "tumor_vs_normal_log2fc": tumor_vs_normal,
            "expressed_in_rip1tag2_tumor": expressed_mouse,
            "expressed_in_human_pannet": expressed_human,
            "mouse_probe": m_probes.get(msym),
            "assayed_in_GSE73514": m_by_gene.get(msym) is not None,
            "verdict": verdict,
            "mouse_extracellular_segments": [list(x) for x in tp_m["ext_segments"]],
            "human_extracellular_segments": [list(x) for x in tp_h["ext_segments"]],
        })

    human_progression = {}
    for sym in HUMAN_SYMBOLS:
        arr = h_by_gene.get(sym)
        if arr is not None:
            prim_vals = [float(arr[h_col_idx[g]]) for g in prim_gsms]
            met_vals = [float(arr[h_col_idx[g]]) for g in met_gsms]
            human_progression[sym] = {
                "primary_median": round(float(np.median(prim_vals)), 4),
                "metastasis_median": round(float(np.median(met_vals)), 4),
                "delta_met_minus_primary": round(float(np.median(met_vals) - np.median(prim_vals)), 4),
                "probe": h_probes.get(sym),
            }
        else:
            human_progression[sym] = None

    sstr2_tp_h = topo["human"]["SSTR2"]
    sstr2_tp_m = topo["mouse"]["SSTR2"]
    residue_topology = sstr2_tp_h["residue_classes"]
    residue_conserved = [
        bool(i < len(sstr2_tp_m["seq"]) and sstr2_tp_h["seq"][i] == sstr2_tp_m["seq"][i])
        for i in range(len(sstr2_tp_h["seq"]))
    ]
    riptag2 = {
        "meta": {
            "title": "RIP1-Tag2 to Human PanNET Cross-Species Translational Bridge",
            "author": AUTHOR,
            "generated_utc": utc,
            "stages": STAGES,
            "stage_n": {s: len(m_stage_samples[s]) for s in STAGES},
            "stage_detail_n": {k: len(v) for k, v in m_stage_detail.items()},
            "sources": {
                "GSE73514": "RIP1-Tag2 staged murine insulinoma, Affymetrix MoGene 1.0 ST (GPL6246), log2 RMA",
                "GSE73339": "Human PanNET primary and metastasis cohort, GEO organism Homo sapiens, Affymetrix HuGene 1.0 ST (GPL6244); used as human progression reference, not as mouse data",
                "UniProt": "Topology and sequence: extracellular segments concatenated then global BLOSUM62 alignment",
            },
            "identity_definition": "Exact global alignment identities / alignment columns * 100 (BLOSUM62, gap open -10, extend -0.5). For SSTR2 domains: positional identity over identical coordinates.",
            "verdict_rules": {
                "Cross-Reactive scFv Candidate": "ectodomain identity >= 85% and expressed in RIP1-Tag2 tumour (stage median > 5.0 log2)",
                "Requires Murine Surrogate scFv": "expressed in both species and ectodomain identity < 85% or not computable",
                "NSG Human Xenograft Only": "low or absent RIP1-Tag2 expression / no murine ortholog",
            },
        },
        "genes": bridge_genes,
        "sstr2": {
            "length": sstr2_tp_h["length"],
            "human_seq": sstr2_tp_h["seq"],
            "mouse_seq": sstr2_tp_m["seq"],
            "residue_topology": residue_topology,
            "residue_conserved_mouse": residue_conserved,
            "tm_helices": [list(x) for x in sstr2_tp_h["tm_segments"]],
            "extracellular_segments": [list(x) for x in sstr2_tp_h["ext_segments"]],
            "domains": sstr2_domains,
        },
        "human_progression_GSE73339": {
            "n_primary": len(prim_gsms),
            "n_metastasis": len(met_gsms),
            "gene_medians": human_progression,
        },
    }
    Path("/vol/riptag2_bridge.json").write_text(json.dumps(riptag2, separators=(",", ":")), encoding="utf-8")
    print("wrote riptag2_bridge.json", Path("/vol/riptag2_bridge.json").stat().st_size, flush=True)

    vol.commit()
    return {
        "status": "ok",
        "cohort_n": surfaceome["meta"]["cohort_n"],
        "replication_rho": replication["spearman_rho"],
        "stage_n": riptag2["meta"]["stage_n"],
        "sstr2_domains": [(d["name"], d["identity_pct"]) for d in sstr2_domains],
        "seconds": round(time.time() - t0, 1),
    }


# ===========================================================================
# FUNCTION B: ESM-2 (650M) T-cell immunogenicity head (L4 GPU)
# ===========================================================================
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
      "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
      "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}
AA20 = "ACDEFGHIKLMNPQRSTVWY"
PHYS_NAMES = ["length", "kd_full", "kd_bulge", "aromatic_bulge", "charge_bulge", "net_charge", "proline_bulge", "glycine_bulge"]


def _phys_vector(seq: str):
    L = len(seq)
    core = seq[3:-1] if L >= 8 else seq
    core = core if len(core) > 0 else seq

    def kd(s):
        return sum(KD.get(a, 0.0) for a in s) / max(len(s), 1)

    arom = sum(1 for a in core if a in "FWY") / max(len(core), 1)
    chg_core = sum({"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0, "H": 0.1}.get(a, 0.0) for a in core) / max(len(core), 1)
    net = sum({"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0, "H": 0.1}.get(a, 0.0) for a in seq)
    pro = sum(1 for a in core if a == "P") / max(len(core), 1)
    gly = sum(1 for a in core if a == "G") / max(len(core), 1)
    return [float(L), kd(seq), kd(core), arom, chg_core, net, pro, gly]


def _norm_allele(a: str):
    s = str(a).upper().replace("HLA-", "").replace("*", "").replace(":", "")
    m = re.match(r"^([ABC])(\d{2})(\d{2})$", s)
    if m:
        return f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}"
    sero = {
        "A1": "HLA-A*01:01", "A2": "HLA-A*02:01", "A3": "HLA-A*03:01", "A11": "HLA-A*11:01",
        "A24": "HLA-A*24:02", "B7": "HLA-B*07:02", "B8": "HLA-B*08:01", "B15": "HLA-B*15:01",
        "B27": "HLA-B*27:05", "B35": "HLA-B*35:01", "B40": "HLA-B*40:01", "C7": "HLA-C*07:02",
    }
    return sero.get(s)


@app.function(image=esm_gpu_image, gpu="L4", volumes={"/vol": vol}, cpu=8.0, memory=16384, timeout=2700)
def train_esm2_tcell_head():
    import numpy as np
    import pandas as pd
    import requests
    import torch
    import torch.nn as nn
    import joblib
    import lightgbm as lgb
    from collections import Counter
    from sklearn.decomposition import PCA
    from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve, precision_recall_curve
    from sklearn.model_selection import GroupKFold
    from sklearn.preprocessing import StandardScaler
    from transformers import AutoTokenizer, AutoModel

    t0 = time.time()
    vol.reload()
    raw = Path("/vol/raw")
    raw.mkdir(parents=True, exist_ok=True)
    utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # ---------------- 1. NIH IEDB human class-I T-cell assays ----------------
    iedb_path = raw / "iedb_class1_clean.parquet"
    if iedb_path.exists():
        idf = pd.read_parquet(iedb_path)
        print("IEDB cache rows", len(idf), flush=True)
    else:
        rows, offset, total = [], 0, None
        base = "https://query-api.iedb.org/tcell_search"
        while True:
            params = {
                "select": "linear_sequence,qualitative_measure,mhc_allele_name,assay_names",
                "host_organism_name": "ilike.*Homo sapiens*",
                "mhc_class": "eq.I",
                "order": "linear_sequence.asc",
                "limit": 10000,
                "offset": offset,
            }
            page = None
            for attempt in range(4):
                try:
                    r = requests.get(base, params=params, headers={"Accept": "application/json", "Prefer": "count=exact"}, timeout=120)
                    r.raise_for_status()
                    page = r.json()
                    cr = r.headers.get("Content-Range", "")
                    if "/" in cr:
                        tot = cr.split("/")[-1].strip()
                        if tot.isdigit():
                            total = int(tot)
                    break
                except Exception as e:  # noqa: BLE001
                    print("IEDB retry", offset, repr(e), flush=True)
                    time.sleep(3 + 3 * attempt)
            if page is None:
                print("IEDB page permanently failed at offset", offset, flush=True)
                break
            if not page:
                break
            rows.extend(page)
            print("IEDB offset", offset, "got", len(page), "total", total, flush=True)
            offset += len(page)
            if len(page) < 10000 or (total is not None and offset >= total):
                break
        if not rows:
            raise RuntimeError("IEDB returned zero rows; aborting before training")
        idf = pd.DataFrame(rows)
        idf = idf[idf["linear_sequence"].notna()].copy()
        idf["sequence"] = idf["linear_sequence"].astype(str).str.strip().str.upper()
        aa_ok = idf["sequence"].map(lambda s: 8 <= len(s) <= 11 and set(s) <= set(AA20))
        idf = idf[aa_ok].copy()
        idf = idf.assign(
            allele_raw=idf["mhc_allele_name"].astype(str),
            assay_names=idf["assay_names"].astype(str),
            q=idf["qualitative_measure"].astype(str),
        )[["sequence", "allele_raw", "assay_names", "q"]].drop_duplicates()
        idf.to_parquet(iedb_path, index=False)
        print("IEDB clean rows", len(idf), flush=True)

    idf["pos"] = idf["q"].str.contains("Positive", case=False, na=False).astype(int)
    # majority vote per (sequence, allele); ambiguous ties dropped
    pair = idf.groupby(["sequence", "allele_raw"])["pos"].agg(["mean", "size"]).reset_index()
    pair = pair[pair["mean"] != 0.5].copy()
    pair["y"] = (pair["mean"] > 0.5).astype(int)
    seq_df = pair.groupby("sequence").agg(y_mean=("y", "mean"), n_pairs=("size", "size")).reset_index()
    seq_df = seq_df[seq_df["y_mean"] != 0.5].copy()
    seq_df["label"] = (seq_df["y_mean"] > 0.5).astype(int)
    seq_df = seq_df.sort_values("sequence").reset_index(drop=True)
    print("IEDB assays", len(idf), "seq-allele pairs", len(pair), "unique peptides", len(seq_df), "positive rate", round(float(seq_df.label.mean()), 4), flush=True)

    MAX_TRAIN = 45000
    if len(seq_df) > MAX_TRAIN:
        rng = np.random.default_rng(42)
        pos_idx = np.where(seq_df["label"].values == 1)[0]
        neg_idx = np.where(seq_df["label"].values == 0)[0]
        n_pos = min(len(pos_idx), int(round(MAX_TRAIN * seq_df["label"].mean())))
        n_neg = MAX_TRAIN - n_pos
        keep = np.concatenate([rng.choice(pos_idx, n_pos, replace=False), rng.choice(neg_idx, min(n_neg, len(neg_idx)), replace=False)])
        seq_df = seq_df.iloc[np.sort(keep)].reset_index(drop=True)
        print("Subsampled training set to", len(seq_df), "peptides", flush=True)

    # Allele anchor frequencies (for the live serverless scorer)
    clean_als = idf.copy()
    clean_als["allele_norm"] = clean_als["allele_raw"].map(_norm_allele)
    bg_counts = Counter("".join(clean_als["sequence"].tolist()))
    bg_tot = max(sum(bg_counts.values()), 1)

    def anchor_block(sub):
        pos = sub[sub["pos"] == 1]["sequence"]
        p2 = Counter(s[1] for s in pos if len(s) > 1)
        pc = Counter(s[-1] for s in pos)
        t2 = max(sum(p2.values()), 1)
        tc = max(sum(pc.values()), 1)
        return {
            "n_positive": int(len(pos)),
            "p2": {a: round(float(p2.get(a, 0)) / t2, 4) for a in AA20},
            "pC": {a: round(float(pc.get(a, 0)) / tc, 4) for a in AA20},
        }

    allele_anchors = {"alleles": {}, "hla_panel": HLA_PANEL,
                      "background": {a: round(float(bg_counts.get(a, 0)) / bg_tot, 4) for a in AA20}}
    for al in HLA_PANEL:
        allele_anchors["alleles"][al] = anchor_block(clean_als[clean_als["allele_norm"] == al])
    allele_anchors["alleles"]["pooled"] = anchor_block(clean_als)
    Path("/vol/allele_anchors.json").write_text(json.dumps(allele_anchors, separators=(",", ":")), encoding="utf-8")

    # ---------------- 2. ESM-2 (650M) embeddings: mean, TCR bulge and max ----------------
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", device, torch.cuda.get_device_name(0) if device == "cuda" else "", flush=True)
    model_name = "facebook/esm2_t33_650M_UR50D"
    tok = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name)
    model = model.half().to(device).eval()
    print("ESM-2 loaded", flush=True)

    def embed(seqs, batch_size=192, tag="embed"):
        full_l, bulge_l, max_l = [], [], []
        with torch.inference_mode():
            for i in range(0, len(seqs), batch_size):
                b = list(seqs[i:i + batch_size])
                enc = tok(b, return_tensors="pt", padding=True, add_special_tokens=True).to(device)
                out = model(**enc).last_hidden_state
                lens = (enc["attention_mask"].sum(1).long() - 2).clamp(min=1)
                maxL = int(lens.max().item())
                res = out[:, 1:1 + maxL, :].float()
                pos = torch.arange(maxL, device=device)[None, :]
                rmask = pos < lens[:, None]
                rm = rmask.float()
                full_mean = (res * rm.unsqueeze(-1)).sum(1) / rm.sum(1, keepdim=True).clamp(min=1)
                bmask = ((pos >= 3) & (pos <= (lens[:, None] - 2))).float()
                has = bmask.sum(1) > 0
                bmean = (res * bmask.unsqueeze(-1)).sum(1) / bmask.sum(1, keepdim=True).clamp(min=1)
                bmean = torch.where(has[:, None], bmean, full_mean)
                rmax = res.masked_fill(~rmask.unsqueeze(-1), -1e4).max(dim=1).values
                full_l.append(full_mean.cpu().numpy().astype(np.float32))
                bulge_l.append(bmean.cpu().numpy().astype(np.float32))
                max_l.append(rmax.cpu().numpy().astype(np.float32))
                if (i // batch_size) % 25 == 0:
                    print(tag, i, "/", len(seqs), flush=True)
        return np.vstack(full_l), np.vstack(bulge_l), np.vstack(max_l)

    AA_IDX = {a: i for i, a in enumerate(AA20)}

    def seq_features(s):
        vec = np.zeros(11 * 20 + 4 + 20 + 400 + 2, dtype=np.float32)
        L = len(s)
        for i, a in enumerate(s):
            if i < 11:
                vec[i * 20 + AA_IDX[a]] = 1.0
        vec[220 + (L - 8)] = 1.0
        for a in s:
            vec[224 + AA_IDX[a]] += 1.0 / L
        for i in range(L - 1):
            vec[244 + AA_IDX[s[i]] * 20 + AA_IDX[s[i + 1]]] += 1.0 / max(L - 1, 1)
        vec[644] = L / 11.0
        vec[645] = sum(1 for a in s if a in "FWY") / L
        return vec

    seqs = seq_df["sequence"].tolist()
    y = seq_df["label"].values.astype(int)
    print("Embedding training peptides:", len(seqs), flush=True)
    full_emb, bulge_emb, max_emb = embed(seqs, tag="train")
    phys = np.asarray([_phys_vector(s) for s in seqs], dtype=np.float32)
    X_emb = np.hstack([full_emb, bulge_emb, max_emb, phys]).astype(np.float32)
    sf = np.asarray([seq_features(s) for s in seqs], dtype=np.float32)
    X_all = np.hstack([X_emb, sf]).astype(np.float32)
    del full_emb, bulge_emb, max_emb
    groups = np.asarray([s[2:7] for s in seqs])
    print("X_emb", X_emb.shape, "X_all", X_all.shape, "embed seconds", round(time.time() - t0, 1), flush=True)

    # ---------------- 3. Leak-free GroupKFold CV (5 folds, group = central 5-mer) ----------------
    def fit_mlp(Xtr, ytr, epochs=16, seed=0):
        torch.manual_seed(seed)
        net = nn.Sequential(
            nn.Linear(Xtr.shape[1], 768), nn.BatchNorm1d(768), nn.GELU(), nn.Dropout(0.4),
            nn.Linear(768, 192), nn.BatchNorm1d(192), nn.GELU(), nn.Dropout(0.25),
            nn.Linear(192, 1),
        ).to(device)
        opt = torch.optim.AdamW(net.parameters(), lr=1.2e-3, weight_decay=3e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
        lossf = nn.BCEWithLogitsLoss()
        xt = torch.tensor(Xtr, dtype=torch.float32, device=device)
        yt = torch.tensor(ytr, dtype=torch.float32, device=device)
        n = len(xt)
        bs = 512
        for _ in range(epochs):
            net.train()
            perm = torch.randperm(n, device=device)
            for i in range(0, n, bs):
                idx = perm[i:i + bs]
                if len(idx) < 2:
                    continue
                opt.zero_grad()
                loss = lossf(net(xt[idx]).squeeze(-1), yt[idx])
                loss.backward()
                opt.step()
            sched.step()
        return net

    def predict_mlp(net, X):
        net.eval()
        xt = torch.tensor(X, dtype=torch.float32, device=device)
        out = []
        with torch.inference_mode():
            for i in range(0, len(xt), 4096):
                out.append(torch.sigmoid(net(xt[i:i + 4096]).squeeze(-1)).cpu().numpy())
        return np.concatenate(out)

    gkf = GroupKFold(n_splits=5)
    oof_a = np.zeros(len(y), dtype=np.float64)
    oof_b = np.zeros(len(y), dtype=np.float64)
    fold_aucs = []
    LGB_PARAMS = dict(
        n_estimators=1200, learning_rate=0.03, num_leaves=63, subsample=0.8,
        subsample_freq=1, colsample_bytree=0.5, min_child_samples=60,
        reg_lambda=2.0, random_state=42, n_jobs=-1, verbose=-1,
    )
    for fi, (tr, va) in enumerate(gkf.split(X_emb, y, groups)):
        sc = StandardScaler()
        Etr = sc.fit_transform(X_emb[tr])
        Eva = sc.transform(X_emb[va])
        pca = PCA(n_components=256, random_state=42)
        Ztr = np.hstack([pca.fit_transform(Etr), sf[tr]])
        Zva = np.hstack([pca.transform(Eva), sf[va]])
        m = lgb.LGBMClassifier(**LGB_PARAMS)
        m.fit(Ztr, y[tr])
        oof_a[va] = m.predict_proba(Zva)[:, 1]
        sca = StandardScaler()
        Xtr_all = sca.fit_transform(X_all[tr]).astype(np.float32)
        Xva_all = sca.transform(X_all[va]).astype(np.float32)
        net = fit_mlp(Xtr_all, y[tr], epochs=16, seed=fi)
        oof_b[va] = predict_mlp(net, Xva_all)
        auc = roc_auc_score(y[va], 0.5 * oof_a[va] + 0.5 * oof_b[va])
        fold_aucs.append(round(float(auc), 4))
        print("fold", fi, "n_train", len(tr), "n_val", len(va),
              "lgbm", round(float(roc_auc_score(y[va], oof_a[va])), 4),
              "mlp", round(float(roc_auc_score(y[va], oof_b[va])), 4),
              "blend", round(float(auc), 4), flush=True)

    oof = 0.5 * oof_a + 0.5 * oof_b
    auroc = float(roc_auc_score(y, oof))
    auprc = float(average_precision_score(y, oof))
    auroc_a = float(roc_auc_score(y, oof_a))
    auroc_b = float(roc_auc_score(y, oof_b))
    print("OOF AUROC", round(auroc, 4), "AUPRC", round(auprc, 4), "lgbm", round(auroc_a, 4), "mlp", round(auroc_b, 4), flush=True)

    # ---- 3b. bootstrap 95% CI of the out-of-fold AUROC (peptide-level resampling) ----
    brng = np.random.default_rng(20261221)
    boot = []
    for _ in range(2000):
        idx = brng.integers(0, len(y), len(y))
        if y[idx].min() == y[idx].max():
            continue
        boot.append(float(roc_auc_score(y[idx], oof[idx])))
    boot_lo, boot_hi = np.percentile(boot, [2.5, 97.5])

    # ---- 3c. label-permutation control: shuffle the labels, retrain the LightGBM head on the same folds ----
    y_perm = brng.permutation(y)
    oof_perm = np.zeros(len(y), dtype=np.float64)
    for fi, (tr, va) in enumerate(gkf.split(X_emb, y_perm, groups)):
        sc_p = StandardScaler()
        Etr_p = sc_p.fit_transform(X_emb[tr])
        Eva_p = sc_p.transform(X_emb[va])
        pca_p = PCA(n_components=256, random_state=42)
        Ztr_p = np.hstack([pca_p.fit_transform(Etr_p), sf[tr]])
        Zva_p = np.hstack([pca_p.transform(Eva_p), sf[va]])
        m_p = lgb.LGBMClassifier(**LGB_PARAMS).fit(Ztr_p, y_perm[tr])
        oof_perm[va] = m_p.predict_proba(Zva_p)[:, 1]
    auroc_perm = float(roc_auc_score(y_perm, oof_perm))
    print("bootstrap 95% CI", round(float(boot_lo), 4), round(float(boot_hi), 4), "n_boot", len(boot),
          "label-permutation AUROC", round(auroc_perm, 4), flush=True)

    # biophysical-only baseline (8 TCR-contact features, same folds)
    oof_phys = np.zeros(len(y))
    for fi, (tr, va) in enumerate(gkf.split(X_emb, y, groups)):
        m = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31, random_state=42, n_jobs=-1, verbose=-1)
        m.fit(phys[tr], y[tr])
        oof_phys[va] = m.predict_proba(phys[va])[:, 1]
    auroc_phys = float(roc_auc_score(y, oof_phys))
    # save the out-of-fold predictions for reuse (about 1 MB)
    pd.DataFrame({
        "y": y.astype(int), "oof": np.round(oof, 5), "oof_lgbm": np.round(oof_a, 5),
        "oof_mlp": np.round(oof_b, 5), "oof_phys": np.round(oof_phys, 5),
    }).to_parquet("/vol/epirank_oof.parquet", index=False)
    m_full = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31, random_state=42, n_jobs=-1, verbose=-1).fit(phys, y)
    phys_imp = {nm: round(float(imp), 2) for nm, imp in zip(PHYS_NAMES, m_full.feature_importances_)}

    # curves
    fpr, tpr, _ = roc_curve(y, oof)
    if len(fpr) > 160:
        idx = np.linspace(0, len(fpr) - 1, 160).astype(int)
        fpr, tpr = fpr[idx], tpr[idx]
    prec, rec, _ = precision_recall_curve(y, oof)
    if len(rec) > 160:
        idx = np.linspace(0, len(rec) - 1, 160).astype(int)
        prec, rec = prec[idx], rec[idx]
    calib = []
    qs = np.quantile(oof, np.linspace(0, 1, 11))
    for i in range(10):
        lo, hi = qs[i], qs[i + 1]
        mask = (oof >= lo) & (oof <= hi if i == 9 else oof < hi)
        if mask.sum() > 0:
            calib.append({"mean_pred": round(float(oof[mask].mean()), 4), "observed": round(float(y[mask].mean()), 4), "n": int(mask.sum())})

    metrics = {
        "meta": {
            "author": AUTHOR, "generated_utc": utc,
            "model": "ESM-2 (650M) mean-pooled full peptide, central TCR-bulge (P4..P(L-1)) and max-pooled embeddings + 8 physicochemical features + 646 sequence descriptors. Head A: StandardScaler -> PCA(256) -> LightGBM on PCA + descriptors. Head B: StandardScaler -> MLP 768-192 (BatchNorm, GELU, dropout) trained on GPU. Equal-weight blend.",
            "training_data": "NIH IEDB human MHC class-I T-cell assays, 8-11mer standard AA, majority vote per (sequence, allele), then per sequence, ambiguous ties dropped",
            "validation": "5-fold GroupKFold grouped by central 5-mer (seq[2:7]) so near-identical peptides never cross folds; MLP predictions come from the final epoch, no validation-based epoch selection",
            "n_assays": int(len(idf)),
            "n_unique_peptides": int(len(seq_df)),
            "n_train": int(len(seq_df)),
            "n_positive": int(y.sum()),
            "positive_rate": round(float(y.mean()), 4),
            "n_negative": int((y == 0).sum()),
            "n_features": int(X_all.shape[1]),
            "n_pca_components": 256,
            "blend_weights": {"lgbm_pca_seq": 0.5, "mlp": 0.5},
        },
        "auroc": round(auroc, 4),
        "auprc": round(auprc, 4),
        "fold_auroc": fold_aucs,
        "auroc_components": {"lgbm_pca256_seq": round(auroc_a, 4), "mlp_768_192": round(auroc_b, 4), "blend": round(auroc, 4)},
        "auroc_biophysical_only": round(auroc_phys, 4),
        "auroc_ci95": [round(float(boot_lo), 4), round(float(boot_hi), 4)],
        "n_bootstrap": int(len(boot)),
        "auroc_label_permutation": round(auroc_perm, 4),
        "physchem_importance": phys_imp,
        "roc": {"fpr": [round(float(x), 4) for x in fpr], "tpr": [round(float(x), 4) for x in tpr]},
        "pr": {"recall": [round(float(x), 4) for x in rec], "precision": [round(float(x), 4) for x in prec]},
        "calibration": calib,
    }
    Path("/vol/epirank_metrics.json").write_text(json.dumps(metrics, separators=(",", ":")), encoding="utf-8")
    print("wrote epirank_metrics.json auroc", metrics["auroc"], "auprc", metrics["auprc"], flush=True)

    # ---------------- 4. Final model fit on all data ----------------
    sc = StandardScaler()
    Etr = sc.fit_transform(X_emb)
    pca = PCA(n_components=256, random_state=42).fit(Etr)
    Z = np.hstack([pca.transform(Etr), sf])
    lgbm = lgb.LGBMClassifier(**LGB_PARAMS).fit(Z, y)
    sca = StandardScaler()
    Xall_s = sca.fit_transform(X_all).astype(np.float32)
    mlp = fit_mlp(Xall_s, y, epochs=16, seed=42)
    mlp_state = {k: v.detach().cpu().numpy() for k, v in mlp.state_dict().items()}
    joblib.dump({
        "scaler_emb": sc, "pca": pca, "lgbm": lgbm, "scaler_all": sca,
        "mlp_state": mlp_state, "mlp_dims": [int(X_all.shape[1]), 768, 192],
        "weights": (0.5, 0.5), "physchem_names": PHYS_NAMES, "n_pca": 256,
    }, "/vol/epirank_model.joblib", compress=3)
    print("saved epirank_model.joblib", round(Path("/vol/epirank_model.joblib").stat().st_size / 1e6, 1), "MB", flush=True)

    # ---------------- 5. Candidate NET peptide library + ESM-2 immunogenicity ----------------
    CAND_TARGETS = [("SSTR2", "P30874"), ("DLL3", "Q9NYJ7"), ("CDH17", "Q12864"),
                    ("SEZ6", "Q53EL9"), ("INSM1", "Q01101"), ("SYP", "P08247"), ("CHGA", "P10645")]
    rows = []
    for gene, acc in CAND_TARGETS:
        rec = json.loads((raw / "uniprot" / f"{acc}.json").read_text(encoding="utf-8"))
        tp = _extract_topology(rec)
        seq = tp["seq"]
        cls = tp["residue_classes"]
        for L in (8, 9, 10, 11):
            for st in range(1, len(seq) - L + 2):
                pep = seq[st - 1:st - 1 + L]
                if any(c not in AA20 for c in pep):
                    continue
                labs = cls[st - 1:st - 1 + L]
                n_ext = labs.count("Extracellular")
                n_jux = labs.count("Juxtamembrane")
                if n_ext == L:
                    domain = "Strict_Extracellular"
                elif n_ext > 0 or n_jux > 0:
                    domain = "Juxtamembrane_Extended_ECD"
                else:
                    domain = "Transmembrane_Intracellular"
                rows.append({"peptide": pep, "gene": gene, "uniprot": acc, "start": st, "end": st + L - 1,
                             "length": L, "domain": domain})
    cand = pd.DataFrame(rows)
    print("candidate peptides", len(cand), cand["gene"].value_counts().to_dict(), flush=True)

    cf, cb, cm = embed(cand["peptide"].tolist(), tag="candidates")
    cp = np.asarray([_phys_vector(s) for s in cand["peptide"]], dtype=np.float32)
    cs = np.asarray([seq_features(s) for s in cand["peptide"]], dtype=np.float32)
    c_emb = np.hstack([cf, cb, cm, cp]).astype(np.float32)
    c_all = np.hstack([c_emb, cs]).astype(np.float32)
    Zc = np.hstack([pca.transform(sc.transform(c_emb)), cs])
    pa = lgbm.predict_proba(Zc)[:, 1]
    pb = predict_mlp(mlp, sca.transform(c_all).astype(np.float32))
    pc = 0.5 * pa + 0.5 * pb
    cand["p_tcr"] = np.round(pc.astype(np.float64), 5)
    cand.to_parquet("/vol/net_peptides_esm2.parquet", index=False)
    print("wrote net_peptides_esm2.parquet", round(Path("/vol/net_peptides_esm2.parquet").stat().st_size / 1e6, 1), "MB", flush=True)

    vol.commit()
    return {"status": "ok", "auroc": metrics["auroc"], "auprc": metrics["auprc"], "n_train": metrics["meta"]["n_train"],
            "auroc_components": metrics["auroc_components"], "candidates": int(len(cand)), "seconds": round(time.time() - t0, 1)}


# ===========================================================================
# FUNCTION C: MHCflurry presentation scoring + final JSON assembly (CPU)
# ===========================================================================
@app.function(image=mhc_image, volumes={"/vol": vol}, cpu=8.0, memory=16384, timeout=2700)
def score_mhcflurry_and_finalize():
    import numpy as np
    import pandas as pd

    t0 = time.time()
    vol.reload()
    utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    from mhcflurry import Class1PresentationPredictor

    pep = pd.read_parquet("/vol/net_peptides_esm2.parquet")
    pep = pep.reset_index(drop=True)
    pep["pep_idx"] = np.arange(len(pep))
    n = len(pep)
    k = len(HLA_PANEL)
    print("scoring peptides", n, "x", k, "alleles", flush=True)

    predictor = Class1PresentationPredictor.load()
    genotypes = {a: [a] for a in HLA_PANEL}
    preds = predictor.predict(
        peptides=pep["peptide"].tolist(),
        alleles=genotypes,
        include_affinity_percentile=True,
        verbose=0,
    )
    print("predicted rows", len(preds), "cols", list(preds.columns), flush=True)

    preds = preds.copy()
    preds["pep_idx"] = preds["peptide_num"].astype(int)
    aff = np.full((n, k), np.nan, dtype=np.float32)
    pres = np.full((n, k), np.nan, dtype=np.float32)
    proc = np.full((n, k), np.nan, dtype=np.float32)
    aff_pct = np.full((n, k), np.nan, dtype=np.float32)
    for j, al in enumerate(HLA_PANEL):
        sub = preds[preds["sample_name"] == al].sort_values("pep_idx")
        idx = sub["pep_idx"].values
        aff[idx, j] = sub["affinity"].values
        pres[idx, j] = sub["presentation_percentile"].values
        proc[idx, j] = sub["processing_score"].values
        if "affinity_percentile" in sub.columns:
            aff_pct[idx, j] = sub["affinity_percentile"].values
    assert np.isfinite(aff).all(), "NaN affinity entries"
    assert np.isfinite(pres).all(), "NaN presentation entries"

    best_aff_idx = np.argmin(aff, axis=1)
    best_pres_idx = np.argmin(pres, axis=1)
    best_aff = aff[np.arange(n), best_aff_idx]
    best_pres = pres[np.arange(n), best_pres_idx]
    n_strong = (aff < 50.0).sum(axis=1)
    n_binder = (aff < 500.0).sum(axis=1)
    promiscuity = n_binder / float(k)

    pres_term = 1.0 - np.clip(best_pres / 2.0, 0.0, 1.0)
    p_tcr = pep["p_tcr"].values.astype(float)
    epirank = 100.0 * (0.45 * pres_term + 0.35 * p_tcr + 0.20 * promiscuity)

    pep["best_allele_idx"] = best_pres_idx
    pep["best_allele"] = [HLA_PANEL[i] for i in best_pres_idx]
    pep["best_affinity_nm"] = [round(float(x), 1) for x in best_aff]
    pep["best_affinity_allele"] = [HLA_PANEL[i] for i in best_aff_idx]
    pep["best_presentation_percentile"] = [round(float(x), 2) for x in best_pres]
    pep["n_strong_binders_50nm"] = n_strong
    pep["n_binders_500nm"] = n_binder
    pep["hla_promiscuity_fraction"] = np.round(promiscuity, 3)
    pep["epirank"] = np.round(epirank, 2)

    # per-allele matrices (compact: 1 decimal below 100 nM, whole nM above; percentile 1 decimal)
    pep["affinities_json"] = [
        [round(float(a), 1) if a < 100 else int(round(float(a))) for a in row] for row in aff
    ]
    pep["presentation_pct_json"] = [
        [round(float(x), 1) for x in row] for row in pres
    ]

    # human-mouse window identity for SSTR2 (equal length 369)
    bridge = json.loads(Path("/vol/riptag2_bridge.json").read_text(encoding="utf-8"))
    sstr2_h = bridge["sstr2"]["human_seq"]
    sstr2_m = bridge["sstr2"]["mouse_seq"]
    mouse_ident = []
    for _, r in pep.iterrows():
        if r["gene"] == "SSTR2":
            hs = sstr2_h[int(r["start"]) - 1:int(r["end"])]
            ms = sstr2_m[int(r["start"]) - 1:int(r["end"])]
            mouse_ident.append(round(100.0 * sum(1 for a, b in zip(hs, ms) if a == b) / len(hs), 1))
        else:
            mouse_ident.append(None)
    pep["mouse_identity_pct"] = mouse_ident

    # 8-mer core self-reference check against the other 27 panel human proteins
    univ = Path("/vol/raw/uniprot")
    seq_by_gene = {}
    for sym, msym, hacc, macc, role in GENE_PANEL:
        rec = json.loads((univ / f"{hacc}.json").read_text(encoding="utf-8"))
        seq_by_gene[sym] = rec["sequence"]["value"]
    out_peps = pep["peptide"].tolist()

    def core8(s):
        return s[:8]

    core = [core8(s) for s in out_peps]
    kmers = {}
    for g, sq in seq_by_gene.items():
        kmers[g] = set(sq[i:i + 8] for i in range(len(sq) - 7))
    self_hit = []
    for s, g in zip(core, pep["gene"].tolist()):
        hit = False
        for og, ks in kmers.items():
            if og != g and s in ks:
                hit = True
                break
        self_hit.append(bool(hit))
    pep["shared_panel_8mer_core"] = self_hit

    # ---------------- build JSON ----------------
    metrics = json.loads(Path("/vol/epirank_metrics.json").read_text(encoding="utf-8"))
    anchors = json.loads(Path("/vol/allele_anchors.json").read_text(encoding="utf-8"))

    def pep_record(r, with_arrays=True):
        rec = {
            "peptide": r["peptide"], "gene": r["gene"], "start": int(r["start"]), "end": int(r["end"]),
            "length": int(r["length"]), "domain": r["domain"], "p_tcr": round(float(r["p_tcr"]), 4),
            "epirank": round(float(r["epirank"]), 2),
            "best_allele": r["best_allele"], "best_affinity_nm": float(r["best_affinity_nm"]),
            "best_presentation_percentile": float(r["best_presentation_percentile"]),
            "n_strong_binders": int(r["n_strong_binders_50nm"]),
            "n_binders_500nm": int(r["n_binders_500nm"]),
            "hla_promiscuity_fraction": float(r["hla_promiscuity_fraction"]),
            "mouse_identity_pct": None if (r["mouse_identity_pct"] is None or not np.isfinite(r["mouse_identity_pct"])) else float(r["mouse_identity_pct"]),
            "shared_panel_8mer_core": bool(r["shared_panel_8mer_core"]),
        }
        if with_arrays:
            rec["affinities_nm"] = r["affinities_json"]
            rec["presentation_percentile"] = r["presentation_pct_json"]
        return rec

    # top 60 per gene (max 420) + all SSTR2 peptides
    top_parts = []
    for g, grp in pep.groupby("gene"):
        top_parts.append(grp.sort_values("epirank", ascending=False).head(60))
    top_df = pd.concat(top_parts).sort_values("epirank", ascending=False).reset_index(drop=True)
    sstr2_df = pep[pep["gene"] == "SSTR2"].sort_values("epirank", ascending=False).reset_index(drop=True)

    peptides_out = [pep_record(r) for _, r in top_df.iterrows()]
    sstr2_peps_out = [pep_record(r) for _, r in sstr2_df.iterrows()]

    # SSTR2 residue track
    topo = bridge["sstr2"]["residue_topology"]
    conserved = bridge["sstr2"]["residue_conserved_mouse"]
    s2 = pep[pep["gene"] == "SSTR2"]
    L = len(sstr2_h)
    max_epi = np.zeros(L)
    max_ptcr = np.zeros(L)
    n_cov = np.zeros(L, dtype=int)
    for _, r in s2.iterrows():
        a, b = int(r["start"]) - 1, int(r["end"])
        max_epi[a:b] = np.maximum(max_epi[a:b], float(r["epirank"]))
        max_ptcr[a:b] = np.maximum(max_ptcr[a:b], float(r["p_tcr"]))
        n_cov[a:b] += 1
    residues = []
    for i in range(L):
        residues.append({
            "pos": i + 1, "aa": sstr2_h[i], "topology": topo[i],
            "conserved_mouse": bool(conserved[i]),
            "max_epirank": round(float(max_epi[i]), 1),
            "max_p_tcr": round(float(max_ptcr[i]), 3),
            "n_peptides": int(n_cov[i]),
        })

    epirank_json = {
        "meta": {
            "title": "NET-EpiRank: SSTR2 and NET antigen peptide-MHC immunogenicity ranker",
            "author": AUTHOR,
            "generated_utc": utc,
            "hla_panel": HLA_PANEL,
            "candidate_genes": sorted(pep["gene"].unique().tolist()),
            "weights": {
                "epirank": "100 * (0.45 * presentation_term + 0.35 * p_tcr_ESM2 + 0.20 * hla_promiscuity_fraction)",
                "presentation_term": "1 - clip(best_presentation_percentile / 2.0, 0, 1)",
                "hla_promiscuity_fraction": "fraction of the 12 HLA supertypes with MHCflurry affinity < 500 nM",
                "binder_thresholds_nm": {"strong": 50, "weak_moderate": 500},
                "elite_presentation_percentile": 0.5,
            },
            "n_peptides_total": int(len(pep)),
            "n_sstr2_peptides": int(len(sstr2_df)),
            "n_peptides_in_payload": int(len(peptides_out)),
            "counts_by_gene": {g: int(c) for g, c in pep["gene"].value_counts().items()},
            "counts_by_domain": {d: int(c) for d, c in pep["domain"].value_counts().items()},
            "mhcflurry_version": "2.1.2",
            "mhcflurry_note": "Affinity and presentation percentile scored with empty flanks (no genomic context available for synthetic windows).",
            "self_reference_note": "shared_panel_8mer_core = first 8-mer of the peptide occurs in another protein of the 28-gene reference panel.",
        },
        "validation": metrics,
        "topology": {
            "gene": "SSTR2", "uniprot": "P30874", "length": L,
            "extracellular_segments": bridge["sstr2"]["extracellular_segments"],
            "tm_helices": bridge["sstr2"]["tm_helices"],
            "domains": bridge["sstr2"]["domains"],
            "residues": residues,
        },
        "peptides": peptides_out,
        "sstr2_peptides": sstr2_peps_out,
        "allele_anchors": anchors,
    }
    out_path = Path("/vol/sstr2_epirank.json")
    out_path.write_text(json.dumps(epirank_json, separators=(",", ":")), encoding="utf-8")
    print("wrote sstr2_epirank.json", round(out_path.stat().st_size / 1e6, 2), "MB", flush=True)

    vol.commit()
    return {
        "status": "ok", "n_peptides": int(len(pep)), "n_sstr2": int(len(sstr2_df)),
        "json_mb": round(out_path.stat().st_size / 1e6, 2),
        "best_sstr2": sstr2_peps_out[0]["peptide"] if sstr2_peps_out else None,
        "best_sstr2_epirank": sstr2_peps_out[0]["epirank"] if sstr2_peps_out else None,
        "seconds": round(time.time() - t0, 1),
    }


# ===========================================================================
# Local entrypoint
# ===========================================================================
@app.local_entrypoint()
def main(steps: str = "A,B,C"):
    steps = [s.strip().upper() for s in steps.split(",") if s.strip()]
    print("NET-ImmunoAtlas pipeline steps:", steps, flush=True)
    if "A" in steps:
        print("=== A: build_expression_and_bridge ===", flush=True)
        print(build_expression_and_bridge.remote(), flush=True)
    if "B" in steps:
        print("=== B: train_esm2_tcell_head ===", flush=True)
        print(train_esm2_tcell_head.remote(), flush=True)
    if "C" in steps:
        print("=== C: score_mhcflurry_and_finalize ===", flush=True)
        print(score_mhcflurry_and_finalize.remote(), flush=True)
    print("PIPELINE COMPLETE", flush=True)
