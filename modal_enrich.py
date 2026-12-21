"""NET-ImmunoAtlas enrichment job (Modal): NK synapse, candidate tables, structure extra.

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Reads the raw inputs already on the volume and writes three small artifacts:
  - nk_synapse.json     sample-level NK ligand / checkpoint / balance scores for GSE98894 (n=212),
                        the 16 x 16 CAR-target co-expression and co-positivity matrices, the NK panel
                        per cohort and the correlation of each CAR target with the NK balance.
  - enrich_tables.json  candidate library length tables, per-allele binder counts (SSTR2 and payload),
                        and the IEDB overlap flag for library peptides.
  - structure_extra.json per-residue relative solvent accessibility from the AlphaFold model and a
                        Kabsch superposition of an experimental SSTR2 structure (7XNA) onto it.

Usage: modal run modal_enrich.py
"""
from __future__ import annotations

import gzip
import io
import json
import math
import tarfile
import time
from pathlib import Path

import modal

app = modal.App("net-immunoatlas-enrich")
vol = modal.Volume.from_name("net-immunoatlas-vol", create_if_missing=True)

enrich_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "numpy==1.26.4", "pandas==2.2.3", "pyarrow==15.0.2",
        "biopython==1.84", "requests==2.32.3",
    )
)

GENE_PANEL = [
    ("SSTR2", "CAR_Target"), ("SSTR5", "CAR_Target"), ("DLL3", "CAR_Target"), ("CDH17", "CAR_Target"),
    ("NCAM1", "CAR_Target"), ("CD276", "CAR_Target"), ("SEZ6", "CAR_Target"), ("GPC2", "CAR_Target"),
    ("GPC3", "CAR_Target"), ("L1CAM", "CAR_Target"), ("TACSTD2", "CAR_Target"), ("CEACAM5", "CAR_Target"),
    ("EPHA2", "CAR_Target"), ("ROR1", "CAR_Target"), ("FOLH1", "CAR_Target"), ("GFRA4", "CAR_Target"),
    ("PVR", "NK_Ligand"), ("NECTIN2", "NK_Ligand"), ("MICA", "NK_Ligand"), ("MICB", "NK_Ligand"),
    ("ULBP1", "NK_Ligand"), ("HLA-E", "NK_Checkpoint"), ("CD47", "NK_Checkpoint"),
    ("TGFB1", "TIME_Suppressor"), ("IL15", "Cytokine_Armoring"),
    ("SYP", "NET_Marker"), ("CHGA", "NET_Marker"), ("INSM1", "NET_Marker"),
]
HUMAN_SYMBOLS = [g for g, _ in GENE_PANEL]
ROLE = dict(GENE_PANEL)
ACTIVATION = ["MICA", "MICB", "ULBP1", "PVR", "NECTIN2"]
CHECKPOINT = ["HLA-E", "CD47", "TGFB1"]


def _series_header(path: Path) -> dict:
    rows: dict = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                rows.setdefault(parts[0], []).append([v.strip().strip('"') for v in parts[1:]])
    return rows


def _spearman_df(df):
    return df.rank().corr()


def compute_nk_synapse() -> dict:
    import numpy as np
    import pandas as pd

    raw = Path("/vol/raw")
    gse_raw = raw / "GSE98894_RAW.tar"
    gse_mat = raw / "GSE98894_series_matrix.txt.gz"
    gene_info = raw / "Homo_sapiens.gene_info.gz"

    panel = set(HUMAN_SYMBOLS)
    entrez_to_symbol = {}
    with gzip.open(gene_info, "rt", errors="replace") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            if len(p) > 2 and p[2] in panel:
                entrez_to_symbol[p[1]] = p[2]
    symbol_to_entrez = {v: k for k, v in entrez_to_symbol.items()}

    hdr = _series_header(gse_mat)
    gsms = hdr["!Sample_geo_accession"][0]
    chars = hdr.get("!Sample_characteristics_ch1", [])
    sample_meta = {}
    for i, gsm in enumerate(gsms):
        kv = {}
        for row in chars:
            if i < len(row):
                k, _, v = row[i].partition(":")
                kv[k.strip().lower()] = v.strip()
        origin = kv.get("origin", "").strip().lower()
        subtype = {"pancreas": "PanNET", "small intestine": "siNET", "rectum": "rNET"}.get(origin, "Other")
        lesion = kv.get("type", "")
        status = "Primary" if lesion.strip().lower().startswith("primary") else "Metastasis"
        sample_meta[gsm] = {"subtype": subtype, "status": status}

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
            if k % 60 == 0:
                print("GSE98894 parsed", k, "/", len(members), flush=True)

    X = pd.DataFrame.from_dict(sample_vals, orient="index", columns=HUMAN_SYMBOLS)
    meta = pd.DataFrame.from_dict(sample_meta, orient="index")
    X = X.join(meta)

    # NK balance per sample (log2 means of the two gene sets)
    act = X[ACTIVATION].mean(axis=1)
    inh = X[CHECKPOINT].mean(axis=1)
    bal = act - inh

    samples = []
    for gsm, row in X.iterrows():
        samples.append({
            "c": row["subtype"], "s": row["status"],
            "a": round(float(act.loc[gsm]), 3), "i": round(float(inh.loc[gsm]), 3), "b": round(float(bal.loc[gsm]), 3),
        })

    def q(vals):
        s = pd.Series(vals).dropna()
        if not len(s):
            return None
        return {"n": int(len(s)), "median": round(float(s.median()), 3), "p25": round(float(s.quantile(0.25)), 3), "p75": round(float(s.quantile(0.75)), 3)}

    fit_by_cohort = {
        "ALL": q(bal),
        "PanNET": q(bal[X["subtype"] == "PanNET"]),
        "siNET": q(bal[X["subtype"] == "siNET"]),
        "rNET": q(bal[X["subtype"] == "rNET"]),
    }

    car = [g for g, r in GENE_PANEL if r == "CAR_Target"]
    car = [g for g in car if g in X.columns]
    coexpr = _spearman_df(X[car]).round(3).values.tolist()
    pos = (X[car] > 3.0).astype(float)
    copos = (pos.T @ pos / len(X)).round(3).values.tolist()

    # correlation of each CAR target with the NK balance across all samples
    corr_with_balance = []
    for g in car:
        s = pd.Series(X[g].astype(float))
        r = float(s.rank().corr(bal.rank()))
        corr_with_balance.append({"gene": g, "rho": round(r, 3)})
    corr_with_balance.sort(key=lambda d: -d["rho"])

    nk_genes = ACTIVATION + CHECKPOINT + ["IL15"]
    nk_panel = {}
    for cohort in ("PanNET", "siNET", "rNET"):
        sub = X[X["subtype"] == cohort]
        nk_panel[cohort] = {"n": int(len(sub)), "genes": {}}
        for g in nk_genes:
            v = sub[g].astype(float)
            nk_panel[cohort]["genes"][g] = {
                "median": round(float(v.median()), 2),
                "pct_positive": round(float((v > 3.0).mean() * 100), 1),
                "role": ROLE.get(g, ""),
            }

    return {
        "meta": {
            "author": "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87",
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "source": "GSE98894 GEP-NET raw counts, log2(CPM+1), n=212 samples; genes from the 28-gene panel",
            "definitions": {
                "activation": ACTIVATION, "checkpoint": CHECKPOINT,
                "nk_balance": "mean log2(activation ligands) - mean log2(Inhibitory: HLA-E, CD47, TGFB1)",
                "coexpression": "Spearman correlation of log2(CPM+1) between the 16 CAR targets across 212 samples",
                "copositivity": "fraction of the 212 samples where both genes exceed 3.0 (positive threshold)",
            },
        },
        "samples": samples,
        "fitness_by_cohort": fit_by_cohort,
        "car_genes": car,
        "coexpr": coexpr,
        "copos": copos,
        "corr_with_balance": corr_with_balance,
        "nk_panel": nk_panel,
    }


def compute_tables() -> dict:
    import pandas as pd

    cand = pd.read_parquet("/vol/net_peptides_esm2.parquet")
    epi = json.loads(Path("/vol/sstr2_epirank.json").read_text(encoding="utf-8"))
    hla = epi["meta"]["hla_panel"]

    # length x gene
    leng = {}
    for gene, sub in cand.groupby("gene"):
        counts = sub["length"].astype(int).value_counts().to_dict()
        leng[gene] = {str(k): int(counts.get(k, 0)) for k in (8, 9, 10, 11)}
    len_tot = cand["length"].astype(int).value_counts().to_dict()
    length_by_len = {str(k): int(len_tot.get(k, 0)) for k in (8, 9, 10, 11)}

    # per-allele binder counts
    def allele_binders(rows):
        n = len(rows)
        out = []
        for i, a in enumerate(hla):
            under500 = sum(1 for r in rows if r.get("affinities_nm") and r["affinities_nm"][i] is not None and r["affinities_nm"][i] < 500)
            under50 = sum(1 for r in rows if r.get("affinities_nm") and r["affinities_nm"][i] is not None and r["affinities_nm"][i] < 50)
            out.append({"allele": a, "n": int(n), "binders_500": int(under500), "strong_50": int(under50),
                        "frac_500": round(under500 / n, 3) if n else 0})
        return out

    sstr2_rows = epi.get("sstr2_peptides", [])
    payload_rows = epi.get("peptides", [])
    allele_sstr2 = allele_binders(sstr2_rows)
    allele_payload = allele_binders(payload_rows)

    # IEDB overlap
    iedb = pd.read_parquet("/vol/raw/iedb_class1_clean.parquet")
    iedb["q"] = iedb["q"].astype(str).str.lower()
    grp = iedb.groupby("sequence")["q"].value_counts().unstack(fill_value=0)
    for col in ("positive", "negative"):
        if col not in grp.columns:
            grp[col] = 0
    known = {}
    union = {}
    for r in payload_rows + sstr2_rows:
        s = r.get("peptide")
        if s and s not in union:
            union[s] = r
    for seq in union:
        if seq in grp.index:
            pos = int(grp.at[seq, "positive"])
            neg = int(grp.at[seq, "negative"])
            if pos + neg > 0:
                known[seq] = [pos, neg]
    # library-wide summary
    cand_seqs = set(cand["peptide"].astype(str))
    in_iedb = [s for s in cand_seqs if s in grp.index]
    pos_major = [s for s in in_iedb if int(grp.at[s, "positive"]) > int(grp.at[s, "negative"])]
    iedb_summary = {
        "n_library": int(len(cand_seqs)), "n_in_iedb": int(len(in_iedb)),
        "n_positive_majority": int(len(pos_major)), "n_payload_union": int(len(union)),
        "n_payload_union_in_iedb": int(len(known)),
    }

    return {
        "meta": {
            "author": "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87",
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        },
        "length_by_gene": leng,
        "length_totals": length_by_len,
        "allele_binders_sstr2": allele_sstr2,
        "allele_binders_payload": allele_payload,
        "iedb_overlap_payload": known,
        "iedb_summary": iedb_summary,
    }


def compute_structure() -> dict:
    import numpy as np
    import requests
    from Bio import Align
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    out = {"meta": {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}}
    bridge = json.loads(Path("/vol/riptag2_bridge.json").read_text(encoding="utf-8"))
    seq = bridge["sstr2"]["human_seq"]
    L = len(seq)

    af_path = Path("/vol/raw/sstr2_af.pdb")
    if not af_path.exists():
        r = requests.get("https://alphafold.ebi.ac.uk/files/AF-P30874-F1-model_v6.pdb",
                         headers={"User-Agent": "Mozilla/5.0"}, timeout=120)
        r.raise_for_status()
        af_path.write_text(r.text, encoding="utf-8")
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("af", str(af_path))
    model = st[0]
    sr = ShrakeRupley()
    sr.compute(model, level="R")
    MAX_ASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "E": 223, "Q": 225, "G": 104, "H": 224,
               "I": 197, "L": 201, "K": 236, "M": 224, "F": 240, "P": 159, "S": 155, "T": 172, "W": 285,
               "Y": 263, "V": 174}
    rsa = [0.0] * L
    for chain in model:
        for res in chain:
            pdb_num = res.id[1]
            if 1 <= pdb_num <= L:
                aa = res.resname[:3]
                aa1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q",
                       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
                       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}.get(aa)
                if aa1 and hasattr(res, "sasa"):
                    rsa[pdb_num - 1] = round(min(1.0, float(res.sasa) / MAX_ASA[aa1]), 3)
        break
    out["rsa"] = rsa

    # experimental structure superposition (7XNA)
    pdb_id = "7XNA"
    try:
        pdb_path = Path(f"/vol/raw/{pdb_id}.pdb")
        if not pdb_path.exists():
            r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=180)
            r.raise_for_status()
            pdb_path.write_text(r.text, encoding="utf-8")
        st_e = parser.get_structure(pdb_id, str(pdb_path))
        model_e = st_e[0]
        # choose the chain with the most CA atoms
        best_chain, best_n = None, 0
        for chain in model_e:
            n_ca = sum(1 for res in chain if "CA" in res)
            if n_ca > best_n:
                best_chain, best_n = chain, n_ca
        chain = best_chain
        res_ids = []
        res_aa = []
        ca_coords = []
        three_to_one = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q",
                        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
                        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
        for res in chain:
            if "CA" in res and res.resname in three_to_one:
                res_ids.append(res.id[1])
                res_aa.append(three_to_one[res.resname])
                ca_coords.append(res["CA"].coord.astype(float))
        chain_seq = "".join(res_aa)
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -10
        aligner.extend_gap_score = -0.5
        aln = next(iter(aligner.align(seq, chain_seq)))
        blocks = aln.aligned  # two arrays of (start, end) blocks
        ref_blocks, chain_blocks = blocks[0], blocks[1]
        mapping = {}
        for (r0, r1), (c0, c1) in zip(ref_blocks, chain_blocks):
            for k in range(r1 - r0):
                mapping[r0 + k + 1] = c0 + k  # uniprot pos -> index in chain arrays
        # AF CA coordinates by uniprot position
        af_ca = {}
        for res in model["A"]:
            if "CA" in res:
                af_ca[res.id[1]] = res["CA"].coord.astype(float)
        common = sorted(p for p in mapping if p in af_ca)
        P = np.array([af_ca[p] for p in common])
        Q = np.array([ca_coords[mapping[p]] for p in common])
        pc, qc = P.mean(0), Q.mean(0)
        P0, Q0 = P - pc, Q - qc
        H = Q0.T @ P0
        U, S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        D = np.diag([1, 1, d])
        R = Vt.T @ D @ U.T
        Q_al = (R @ Q0.T).T
        rmsd = float(np.sqrt(((Q_al - P0) ** 2).sum(1).mean()))
        out["pdb"] = {"id": pdb_id, "chain": str(chain.id), "n_matched": len(common), "rmsd_angstrom": round(rmsd, 2),
                      "note": "Kabsch superposition of shared C-alpha atoms (experimental onto AlphaFold model)"}
        out["exp"] = [[int(p), round(float(c[0] + pc[0]), 2), round(float(c[1] + pc[1]), 2), round(float(c[2] + pc[2]), 2)]
                      for p, c in zip(common, Q_al)]
    except Exception as e:  # noqa: BLE001
        out["pdb"] = {"error": str(e)[:200]}
    return out


@app.function(image=enrich_image, volumes={"/vol": vol}, cpu=4, memory=4096, timeout=1800)
def build_enrich() -> dict:
    t0 = time.time()
    summary = {}
    nk = compute_nk_synapse()
    Path("/vol/nk_synapse.json").write_text(json.dumps(nk, separators=(",", ":")), encoding="utf-8")
    summary["nk"] = {"samples": len(nk["samples"]), "fitness": nk["fitness_by_cohort"].get("ALL")}
    tbl = compute_tables()
    Path("/vol/enrich_tables.json").write_text(json.dumps(tbl, separators=(",", ":")), encoding="utf-8")
    summary["tables"] = tbl.get("iedb_summary")
    try:
        stx = compute_structure()
        Path("/vol/structure_extra.json").write_text(json.dumps(stx, separators=(",", ":")), encoding="utf-8")
        summary["structure"] = {"pdb": stx.get("pdb"), "rsa_mean": round(sum(stx.get("rsa", [])) / max(1, len(stx.get("rsa", []))), 3)}
    except Exception as e:  # noqa: BLE001
        summary["structure"] = {"error": str(e)[:200]}
    summary["seconds"] = round(time.time() - t0, 1)
    vol.commit()
    return summary


@app.local_entrypoint()
def main():
    print(json.dumps(build_enrich.remote(), indent=1))
