"""NET-ImmunoAtlas serverless web app + live peptide scorer (Modal).

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Deploy: modal deploy modal_serve.py
Idle cost $0: scaledown_window=60 lets the container scale to zero.
"""

import json
import math
from pathlib import Path

import modal

app = modal.App("net-immunoatlas")
vol = modal.Volume.from_name("net-immunoatlas-vol", create_if_missing=True)

serve_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("fastapi[standard]==0.115.4")
    .add_local_dir("web", remote_path="/srv/web")
)

HLA_PANEL = [
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*11:01",
    "HLA-A*24:02", "HLA-B*07:02", "HLA-B*08:01", "HLA-B*15:01",
    "HLA-B*27:05", "HLA-B*35:01", "HLA-B*40:01", "HLA-C*07:02",
]
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
      "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
      "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5}


def _load_epirank() -> dict:
    for p in (Path("/vol/sstr2_epirank.json"), Path("/srv/web/data/sstr2_epirank.json")):
        if p.exists():
            return json.loads(p.read_text(encoding="utf-8"))
    raise FileNotFoundError("sstr2_epirank.json not found")


@app.function(
    image=serve_image,
    volumes={"/vol": vol},
    cpu=0.5,
    memory=1024,
    scaledown_window=60,
    max_containers=3,
)
@modal.asgi_app()
def web():
    from fastapi import FastAPI, HTTPException
    from fastapi.middleware.cors import CORSMiddleware
    from fastapi.responses import FileResponse
    from fastapi.staticfiles import StaticFiles
    from pydantic import BaseModel

    api = FastAPI(title="NET-ImmunoAtlas API", docs_url="/api/docs", redoc_url=None)
    api.add_middleware(
        CORSMiddleware, allow_origins=["*"], allow_methods=["*"], allow_headers=["*"]
    )

    cache: dict = {}

    def state() -> dict:
        if "epirank" not in cache:
            epi = _load_epirank()
            lookup = {}
            for key in ("peptides", "sstr2_peptides"):
                for rec in epi.get(key, []):
                    s = rec.get("peptide")
                    if s and (s not in lookup or rec.get("epirank", 0) > lookup[s].get("epirank", 0)):
                        lookup[s] = rec
            cache["epirank"] = epi
            cache["lookup"] = lookup
            cache["anchors"] = epi.get("allele_anchors", {})
        return cache

    class PeptideReq(BaseModel):
        sequence: str
        allele: str = "HLA-A*02:01"

    @api.get("/api/health")
    def health():
        try:
            st = state()
            n = st["epirank"].get("meta", {}).get("n_peptides_total")
        except Exception:  # noqa: BLE001
            n = None
        return {
            "status": "ok",
            "author": "A. Z. Abdelaal, MBBCh, PGD",
            "repo": "github.com/DrGM87/net-immunoatlas",
            "n_precomputed_peptides": n,
            "hla_panel": HLA_PANEL,
        }

    def _anchor_fit(seq: str, allele: str) -> float:
        anchors = state()["anchors"]
        alleles = anchors.get("alleles", {})
        block = alleles.get(allele) or alleles.get("pooled")
        if not block:
            return 0.5
        p2 = block.get("p2", {})
        pC = block.get("pC", {})
        m2 = max(p2.values()) if p2 else 1.0
        mC = max(pC.values()) if pC else 1.0
        v2 = min(1.0, (p2.get(seq[1], 0.0) / m2) if m2 > 0 else 0.0)
        vC = min(1.0, (pC.get(seq[-1], 0.0) / mC) if mC > 0 else 0.0)
        return round(0.55 * v2 + 0.45 * vC, 3)

    def _tcr_biophys(seq: str) -> float:
        core = seq[3:-1] if len(seq) >= 8 else seq
        core = core if core else seq
        hydro = sum(KD.get(a, 0.0) for a in core) / max(len(core), 1)
        arom = sum(1 for a in core if a in "FWY") / max(len(core), 1)
        return round(min(1.0, max(0.05, 0.42 + 0.08 * hydro + 0.65 * arom)), 3)

    @api.post("/api/score-peptide")
    def score_peptide(req: PeptideReq):
        seq = req.sequence.strip().upper()
        allele = req.allele.strip()
        if not (8 <= len(seq) <= 14) or any(c not in AA20 for c in seq):
            raise HTTPException(400, "Provide an 8-14 aa sequence using standard 20 amino acids.")
        if allele not in HLA_PANEL:
            allele = "HLA-A*02:01"
        st = state()
        hit = st["lookup"].get(seq)
        anchor = _anchor_fit(seq, allele)
        tcr = _tcr_biophys(seq)

        if hit is not None:
            hla = st["epirank"].get("meta", {}).get("hla_panel", HLA_PANEL)
            idx = hla.index(allele) if allele in hla else None
            aff = None
            pres_pct = None
            if idx is not None and hit.get("affinities_nm"):
                aff = hit["affinities_nm"][idx]
                pres_pct = hit.get("presentation_percentile", [None] * len(hla))[idx]
            return {
                "sequence": seq, "length": len(seq), "allele": allele,
                "method": "precomputed_mhcflurry_esm2",
                "matched_gene": hit.get("gene"),
                "matched_position": f"{hit.get('start')}-{hit.get('end')}",
                "matched_domain": hit.get("domain"),
                "anchor_fit": anchor,
                "tcr_immunogenicity_prob": hit.get("p_tcr", tcr),
                "epirank_score": hit.get("epirank"),
                "precomputed_best_allele": hit.get("best_allele"),
                "best_affinity_nm": hit.get("best_affinity_nm"),
                "best_presentation_percentile": hit.get("best_presentation_percentile"),
                "affinity_nm_selected_allele": aff,
                "presentation_percentile_selected_allele": pres_pct,
                "hla_promiscuity_fraction": hit.get("hla_promiscuity_fraction"),
                "mouse_identity_pct": hit.get("mouse_identity_pct"),
                "note": "Exact precomputed MHCflurry 2.1.2 + ESM-2 entry.",
            }

        epirank_fallback = round(100.0 * (0.55 * anchor + 0.45 * tcr), 1)
        return {
            "sequence": seq, "length": len(seq), "allele": allele,
            "method": "anchor_pwm_biophysical_fallback",
            "anchor_fit": anchor,
            "tcr_immunogenicity_prob": tcr,
            "epirank_score": epirank_fallback,
            "note": "Not in the precomputed NET antigen library: scored with the allele anchor frequency model plus TCR-contact biophysics.",
        }

    @api.get("/data/{filename}")
    def get_data(filename: str):
        if "/" in filename or ".." in filename:
            raise HTTPException(400, "bad filename")
        for p in (Path("/vol") / filename, Path("/srv/web/data") / filename):
            if p.exists():
                return FileResponse(p, headers={"Cache-Control": "public, max-age=300"})
        raise HTTPException(404, "artifact not found")

    api.mount("/", StaticFiles(directory="/srv/web", html=True), name="static")
    return api
