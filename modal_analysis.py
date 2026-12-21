"""NET-ImmunoAtlas analysis workload (Modal): robustness, sensitivity and calibration checks.

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

This is the "proof of concept" compute job behind the robustness charts. It reads the
published artifact from the volume and writes analysis_robustness.json back. Four checks:

  1. Weight Monte-Carlo: 20,000 Dirichlet draws around (0.45, 0.35, 0.20) recompute
     NET-EpiRank for every payload peptide. Reports how often each top peptide stays in the
     top 20 and its rank interval (5th, 50th, 95th percentile).
  2. Top-20 set stability: how many of the baseline top 20 stay in the top 20 under each
     weight draw (mean overlap and the fraction of draws that keep all 20).
  3. Leave-one-component-out: Spearman correlation of the full ranking with the ranking that
     drops one term (weights renormalised).
  4. Calibration and structure: expected calibration error (ECE) from the 10 validation bins,
     and the correlation matrix of the four score components across all SSTR2 windows.

Usage:
    modal run modal_analysis.py
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import modal

app = modal.App("net-immunoatlas-analysis")
vol = modal.Volume.from_name("net-immunoatlas-vol", create_if_missing=True)

analysis_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("numpy==1.26.4")
)

WEIGHTS = (0.45, 0.35, 0.20)
N_DIRICHLET = 20000
DIRICHLET_K = 40.0
N_PERM = 5000
SEED = 20261221


def _components(rows: list[dict]) -> tuple:
    import numpy as np

    pres = np.array([max(0.0, min(1.0, 1.0 - (r.get("best_presentation_percentile") or 0.0) / 2.0)) for r in rows])
    ptcr = np.array([r.get("p_tcr") or 0.0 for r in rows])
    prom = np.array([r.get("hla_promiscuity_fraction") or 0.0 for r in rows])
    rr = np.array([r.get("epirank") or 0.0 for r in rows])
    return pres, ptcr, prom, rr


def _rank_desc(scores):
    import numpy as np

    order = np.argsort(-scores, kind="mergesort")
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(scores) + 1)
    return ranks


def _spearman(a, b):
    import numpy as np

    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean()
    rb -= rb.mean()
    denom = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / denom) if denom > 0 else 0.0


def run_analysis() -> dict:
    import numpy as np

    t0 = time.time()
    epi = None
    for p in (Path("/vol/sstr2_epirank.json"), Path("/srv/sstr2_epirank.json")):
        if p.exists():
            epi = json.loads(p.read_text(encoding="utf-8"))
            break
    if epi is None:
        raise FileNotFoundError("sstr2_epirank.json not on the volume")

    rows = epi.get("peptides", [])
    if not rows:
        raise ValueError("empty peptides payload")
    n = len(rows)
    pres, ptcr, prom, rr = _components(rows)
    w = np.array(WEIGHTS, dtype=float)
    base = 100.0 * (w[0] * pres + w[1] * ptcr + w[2] * prom)
    rank0 = _rank_desc(base)
    top20_idx = np.argsort(rank0)[:20]

    # ---------- 1. Dirichlet weight Monte Carlo
    rng = np.random.default_rng(SEED)
    alpha = np.array(WEIGHTS) * DIRICHLET_K
    draws = rng.dirichlet(alpha, size=N_DIRICHLET)
    comp = np.stack([pres, ptcr, prom], axis=1)  # (n, 3)
    top20_counts = np.zeros(n, dtype=np.int64)
    rank_samples = np.zeros((N_DIRICHLET, 20), dtype=np.int32)  # ranks of the baseline top-20 set
    order20 = np.argsort(rank0)[:20]
    base_top20 = set(order20.tolist())
    spearman_draws = np.empty(2000)
    overlaps = np.empty(N_DIRICHLET)
    for d in range(N_DIRICHLET):
        s = 100.0 * (comp @ draws[d])
        order = np.argsort(-s, kind="quicksort")
        top = order[:20]
        top20_counts[top] += 1
        overlaps[d] = len(base_top20.intersection(top.tolist()))
        ranks = np.empty(n, dtype=np.int32)
        ranks[order] = np.arange(1, n + 1, dtype=np.int32)
        rank_samples[d] = ranks[order20]
    # rank correlation on a 2,000-draw subsample
    for j in range(2000):
        s = 100.0 * (comp @ draws[j])
        spearman_draws[j] = _spearman(base, s)

    top20_mc = []
    for k, i in enumerate(order20):
        r = rank_samples[:, k]
        top20_mc.append({
            "peptide": rows[i]["peptide"], "gene": rows[i].get("gene"),
            "epirank": round(float(rr[i]), 2),
            "top20_freq": round(float(top20_counts[i] / N_DIRICHLET), 4),
            "rank_p05": int(np.percentile(r, 5)), "rank_p50": int(np.percentile(r, 50)),
            "rank_p95": int(np.percentile(r, 95)),
        })
    top20_mc.sort(key=lambda x: -x["top20_freq"])

    # ---------- 2. leave-one-component-out
    loo = {}
    labels = ["presentation", "pTCR", "promiscuity"]
    for drop in range(3):
        w2 = np.array([w[i] if i != drop else 0.0 for i in range(3)])
        w2 = w2 / w2.sum()
        s2 = 100.0 * (w2[0] * pres + w2[1] * ptcr + w2[2] * prom)
        r2 = _rank_desc(s2)
        top20_set = set(np.argsort(r2)[:20].tolist())
        loo[labels[drop]] = {
            "spearman_vs_full": round(float(_spearman(base, s2)), 4),
            "top20_overlap": int(len(top20_set & set(order20.tolist()))),
        }

    # ---------- 4. ECE from the validation bins + component correlation on all SSTR2 windows
    cal = (epi.get("validation") or {}).get("calibration") or []
    ntot = sum(c.get("n", 0) for c in cal) or 1
    ece = float(sum(c.get("n", 0) * abs((c.get("observed") or 0) - (c.get("mean_pred") or 0)) for c in cal) / ntot)
    s2 = epi.get("sstr2_peptides", [])
    p2, t2, m2, r2 = _components(s2)
    mat_vals = [np.clip(100.0 * (w[0] * p2 + w[1] * t2 + w[2] * m2), 0, 100), p2 * 100, t2 * 100, m2 * 100]
    mat_labels = ["EpiRank", "Presentation term", "ESM-2 pTCR", "HLA promiscuity"]
    corr = np.corrcoef(np.stack(mat_vals))
    corr = np.round(corr, 3).tolist()

    out = {
        "meta": {
            "author": "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87",
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "engine": "Modal (CPU), numpy 1.26.4",
            "n_peptides": n,
            "weights_a_note": None,
        },
        "weights": {"presentation": 0.45, "pTCR": 0.35, "promiscuity": 0.20},
        "monte_carlo": {
            "n_draws": N_DIRICHLET, "dirichlet_concentration_k": DIRICHLET_K,
            "spearman_p05": round(float(np.percentile(spearman_draws, 5)), 4),
            "spearman_p50": round(float(np.percentile(spearman_draws, 50)), 4),
            "spearman_p95": round(float(np.percentile(spearman_draws, 95)), 4),
            "top20_overlap_mean": round(float(overlaps.mean()), 2),
            "top20_overlap_p05": round(float(np.percentile(overlaps, 5)), 1),
            "top20_intact_frac": round(float((overlaps == 20).mean()), 4),
            "top20": top20_mc,
        },
        "leave_one_out": loo,
        "calibration_ece": round(ece, 4),
        "component_corr": {"labels": mat_labels, "matrix": corr},
        "seconds": round(time.time() - t0, 2),
    }
    out["meta"]["weights_a_note"] = "weights passed through the MC stay centred on the shipped values"
    Path("/vol/analysis_robustness.json").write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
    return out


@app.function(image=analysis_image, volumes={"/vol": vol}, cpu=2, memory=2048, timeout=900)
def analyse() -> dict:
    result = run_analysis()
    vol.commit()
    return result


@app.local_entrypoint()
def main():
    res = analyse.remote()
    print("analysis seconds:", res.get("seconds"))
    print("spearman median:", res["monte_carlo"]["spearman_p50"], "p05..p95:", res["monte_carlo"]["spearman_p05"], res["monte_carlo"]["spearman_p95"])
    print("top20 by frequency:")
    for row in res["monte_carlo"]["top20"][:10]:
        print("  ", row["peptide"], row["gene"], "freq", row["top20_freq"], "rank", row["rank_p05"], row["rank_p50"], row["rank_p95"])
    print("leave-one-out:", res["leave_one_out"])
    print("ECE:", res["calibration_ece"])
