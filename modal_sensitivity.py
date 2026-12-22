"""Fold-grouping sensitivity check for the NET-EpiRank ESM-2 head (Modal, L4 GPU).

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Addresses the critique that GroupKFold by the central 5-mer (seq[2:7]) may let 1-residue-shifted
near-duplicates fall into different folds. The same training data, embeddings, PCA, LightGBM head
and MLP head as modal_pipeline.py function B are re-trained under a second grouping key (the
7-mer seq[1:7]) and the two out-of-fold AUROCs are reported side by side. Existing artifacts are
not touched: the output is a new file on the volume, analysis_sensitivity.json.

Run:  modal run modal_sensitivity.py
"""
from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path

import modal

AUTHOR = "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87"
AA20 = "ACDEFGHIKLMNPQRSTVWY"
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
      "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
      "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}

app = modal.App("net-immunoatlas-sensitivity")
vol = modal.Volume.from_name("net-immunoatlas-vol", create_if_missing=True)

esm_gpu_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "torch==2.4.1", "transformers==4.45.2", "scikit-learn==1.5.2",
        "lightgbm==4.5.0", "pandas==2.2.3", "numpy==1.26.4",
        "requests==2.32.3", "joblib==1.4.2", "pyarrow==15.0.2",
    )
)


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


@app.function(image=esm_gpu_image, gpu="L4", volumes={"/vol": vol}, cpu=8.0, memory=16384, timeout=3600)
def sensitivity_job():
    import numpy as np
    import pandas as pd
    import torch
    import torch.nn as nn
    import lightgbm as lgb
    from transformers import AutoTokenizer, AutoModel
    from sklearn.decomposition import PCA
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import GroupKFold
    from sklearn.preprocessing import StandardScaler

    t0 = time.time()
    utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    vol.reload()

    # ---------------- 1. rebuild the exact training frame of modal_pipeline.py function B ----------------
    idf = pd.read_parquet("/vol/raw/iedb_class1_clean.parquet")
    idf["pos"] = idf["q"].str.contains("Positive", case=False, na=False).astype(int)
    pair = idf.groupby(["sequence", "allele_raw"])["pos"].agg(["mean", "size"]).reset_index()
    pair = pair[pair["mean"] != 0.5].copy()
    pair["y"] = (pair["mean"] > 0.5).astype(int)
    seq_df = pair.groupby("sequence").agg(y_mean=("y", "mean"), n_pairs=("size", "size")).reset_index()
    seq_df = seq_df[seq_df["y_mean"] != 0.5].copy()
    seq_df["label"] = (seq_df["y_mean"] > 0.5).astype(int)
    seq_df = seq_df.sort_values("sequence").reset_index(drop=True)
    print("IEDB assays", len(idf), "seq-allele pairs", len(pair), "unique peptides", len(seq_df),
          "positive rate", round(float(seq_df.label.mean()), 4), flush=True)
    if len(seq_df) != 30934:
        print("WARNING: expected 30,934 training peptides, got", len(seq_df), flush=True)

    seqs = seq_df["sequence"].tolist()
    y = seq_df["label"].values.astype(int)

    # ---------------- 2. ESM-2 (650M) embeddings: mean, TCR bulge and max ----------------
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", device, torch.cuda.get_device_name(0) if device == "cuda" else "", flush=True)
    model_name = "facebook/esm2_t33_650M_UR50D"
    tok = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name)
    model = model.half().to(device).eval()
    print("ESM-2 loaded", flush=True)

    def embed(seq_list, batch_size=192, tag="embed"):
        full_l, bulge_l, max_l = [], [], []
        with torch.inference_mode():
            for i in range(0, len(seq_list), batch_size):
                b = list(seq_list[i:i + batch_size])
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
                    print(tag, i, "/", len(seq_list), flush=True)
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

    print("Embedding training peptides:", len(seqs), flush=True)
    full_emb, bulge_emb, max_emb = embed(seqs, tag="train")
    phys = np.asarray([_phys_vector(s) for s in seqs], dtype=np.float32)
    X_emb = np.hstack([full_emb, bulge_emb, max_emb, phys]).astype(np.float32)
    sf = np.asarray([seq_features(s) for s in seqs], dtype=np.float32)
    X_all = np.hstack([X_emb, sf]).astype(np.float32)
    del full_emb, bulge_emb, max_emb
    print("X_emb", X_emb.shape, "X_all", X_all.shape, "embed seconds", round(time.time() - t0, 1), flush=True)

    # ---------------- 3. identical heads, two grouping keys ----------------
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

    LGB_PARAMS = dict(
        n_estimators=1200, learning_rate=0.03, num_leaves=63, subsample=0.8,
        subsample_freq=1, colsample_bytree=0.5, min_child_samples=60,
        reg_lambda=2.0, random_state=42, n_jobs=-1, verbose=-1,
    )

    def run_cv(groups, tag):
        gkf = GroupKFold(n_splits=5)
        oof_a = np.zeros(len(y), dtype=np.float64)
        oof_b = np.zeros(len(y), dtype=np.float64)
        fold_aucs = []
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
            print(tag, "fold", fi, "n_train", len(tr), "n_val", len(va),
                  "lgbm", round(float(roc_auc_score(y[va], oof_a[va])), 4),
                  "mlp", round(float(roc_auc_score(y[va], oof_b[va])), 4),
                  "blend", round(float(auc), 4), flush=True)
        blend = float(roc_auc_score(y, 0.5 * oof_a + 0.5 * oof_b))
        out = {
            "auroc_blend": round(blend, 4),
            "auroc_lgbm": round(float(roc_auc_score(y, oof_a)), 4),
            "auroc_mlp": round(float(roc_auc_score(y, oof_b)), 4),
            "fold_auroc": fold_aucs,
            "n_groups": int(len(set(groups.tolist()))),
            "seconds": round(time.time() - t0, 1),
        }
        print(tag, "OOF", out, flush=True)
        return out

    five = np.asarray([s[2:7] for s in seqs])
    seven = np.asarray([s[1:7] for s in seqs])
    out = {}
    out["central_5mer"] = run_cv(five, "5mer")
    out["central_7mer"] = run_cv(seven, "7mer")
    delta = round(out["central_7mer"]["auroc_blend"] - out["central_5mer"]["auroc_blend"], 4)

    result = {
        "meta": {
            "author": AUTHOR,
            "generated_utc": utc,
            "title": "Fold-grouping sensitivity of the NET-EpiRank ESM-2 head",
            "question": "Does the out-of-fold AUROC survive if peptides are grouped by a different near-duplicate key than the central 5-mer?",
            "method": "Same training peptides, ESM-2 650M embeddings (mean, TCR bulge, max), physicochemical and sequence descriptors, PCA(256) + LightGBM head, MLP 768-192 head and equal-weight blend as modal_pipeline.py function B; only the GroupKFold groups change.",
            "schemes": {
                "central_5mer": "group = seq[2:7] (the shipped model)",
                "central_7mer": "group = seq[1:7] (alternative near-duplicate key)",
            },
            "n_train": int(len(seq_df)),
            "n_positive": int(y.sum()),
            "note": "A shift-sensitive sensitivity check requested in the audit. Existing artifacts are untouched; baseline fold AUROC may differ from the shipped 0.7035 in the third decimal because GPU training is not bit-deterministic.",
        },
        "schemes": out,
        "delta_blend": delta,
    }
    Path("/vol/analysis_sensitivity.json").write_text(json.dumps(result, separators=(",", ":")), encoding="utf-8")
    vol.commit()
    print("wrote analysis_sensitivity.json delta", delta, "seconds", round(time.time() - t0, 1), flush=True)
    return {"five": out["central_5mer"], "seven": out["central_7mer"], "delta": delta, "seconds": round(time.time() - t0, 1)}


@app.local_entrypoint()
def main():
    print(json.dumps(sensitivity_job.remote(), indent=1))
