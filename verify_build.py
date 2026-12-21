"""NET-ImmunoAtlas automated verification gate.

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Usage:
    python verify_build.py                 # static gates (JSON integrity, blind-CV, JS syntax)
    python verify_build.py --url <base>    # adds the live HTTP gate for the deployed Modal app
"""
from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WEB = ROOT / "web"
DATA = WEB / "data"
AUTHOR = "A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87"

TEXT_SUFFIXES = {".py", ".html", ".js", ".css", ".json", ".md"}
SKIP_DIRS = {"vendor", "logs", "__pycache__", ".git"}


def _walk_files():
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        if any(part in SKIP_DIRS for part in p.parts):
            continue
        yield p


class Gates:
    def __init__(self):
        self.results = []

    def check(self, name: str, ok: bool, detail: str = ""):
        self.results.append((name, bool(ok), detail))
        print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" :: {detail}" if detail else ""))

    @property
    def ok(self) -> bool:
        return all(r[1] for r in self.results)


def has_bad_number(obj) -> bool:
    if isinstance(obj, float):
        return math.isnan(obj) or math.isinf(obj)
    if isinstance(obj, dict):
        return any(has_bad_number(v) for v in obj.values())
    if isinstance(obj, list):
        return any(has_bad_number(v) for v in obj)
    return False


def gate_json_integrity(g: Gates):
    # ---- surfaceome ----
    surf = json.loads((DATA / "surfaceome_safety.json").read_text(encoding="utf-8"))
    genes = surf.get("genes", [])
    cn = surf.get("meta", {}).get("cohort_n", {})
    g.check("surfaceome: 28 genes", len(genes) == 28, f"found {len(genes)}")
    g.check("surfaceome: PanNET n >= 110", cn.get("PanNET_GSE98894", 0) >= 110, f"n={cn.get('PanNET_GSE98894')}")
    g.check("surfaceome: siNET n >= 70", cn.get("siNET_GSE98894", 0) >= 70, f"n={cn.get('siNET_GSE98894')}")
    g.check("surfaceome: GSE118014 n == 33", cn.get("GSE118014_PanNET") == 33, f"n={cn.get('GSE118014_PanNET')}")
    g.check("surfaceome: >= 15 GTEx tissues", len(surf.get("gtex_tissues", [])) >= 15, f"n={len(surf.get('gtex_tissues', []))}")
    g.check("surfaceome: zero NaN/Infinity", not has_bad_number(surf))

    # ---- riptag2 bridge ----
    bridge = json.loads((DATA / "riptag2_bridge.json").read_text(encoding="utf-8"))
    bg = bridge.get("genes", [])
    stages = bridge.get("meta", {}).get("stages", [])
    g.check("riptag2: 28 human-mouse pairs", len(bg) == 28, f"found {len(bg)}")
    g.check("riptag2: 5 stages", len(stages) == 5, f"stages={stages}")
    all_have_5 = all(set(x.get("stage_median", {}).keys()) == set(stages) for x in bg)
    g.check("riptag2: every gene has all 5 stage medians", all_have_5)
    doms = {d["name"]: d for d in bridge.get("sstr2", {}).get("domains", [])}
    e1 = doms.get("ECL1", {}).get("identity_pct")
    e2 = doms.get("ECL2", {}).get("identity_pct")
    g.check("riptag2: SSTR2 ECL1 identity == 100.0%", e1 == 100.0, f"ECL1={e1}")
    g.check("riptag2: SSTR2 ECL2 identity == 100.0%", e2 == 100.0, f"ECL2={e2}")
    g.check("riptag2: zero NaN/Infinity", not has_bad_number(bridge))

    # ---- epirank ----
    epi = json.loads((DATA / "sstr2_epirank.json").read_text(encoding="utf-8"))
    s2 = epi.get("sstr2_peptides", [])
    hla = epi.get("meta", {}).get("hla_panel", [])
    residues = epi.get("topology", {}).get("residues", [])
    auroc = epi.get("validation", {}).get("auroc")
    g.check("epirank: >= 100 scored SSTR2 peptides", len(s2) >= 100, f"n={len(s2)}")
    g.check("epirank: 12 HLA supertypes", len(hla) == 12, f"n={len(hla)}")
    g.check("epirank: 369-residue topology map", len(residues) == 369, f"n={len(residues)}")
    with12 = sum(1 for r in s2 if len(r.get("affinities_nm", [])) == 12)
    g.check("epirank: SSTR2 peptides carry 12-allele affinities", with12 == len(s2) and with12 > 0, f"{with12}/{len(s2)}")
    g.check("epirank: out-of-fold ROC-AUC >= 0.68", auroc is not None and auroc >= 0.68, f"AUROC={auroc}")
    g.check("epirank: zero NaN/Infinity", not has_bad_number(epi))

    # ---- AlphaFold fold bundle (C-alpha coordinates for the 3D view)
    fold_txt = (DATA / "sstr2_fold.js").read_text(encoding="utf-8")
    fold = json.loads(fold_txt[fold_txt.index("{"): fold_txt.rindex("}") + 1])
    g.check("fold: 369 C-alpha positions", len(fold.get("positions", [])) == 369, f"n={len(fold.get('positions', []))}")
    g.check("fold: 369 pLDDT values", len(fold.get("plddt", [])) == 369)


def gate_blind_cv(g: Gates):
    # tokens are assembled at runtime so this gate file never contains them itself
    banned_name = "ma" + "hmoud"
    banned_domain = "drmah" + "moudaza"
    name_hits, domain_hits, dash_hits, author_hits = [], [], [], []
    for p in _walk_files():
        if p.suffix.lower() not in TEXT_SUFFIXES:
            continue
        if p.stat().st_size > 8_000_000:
            continue
        try:
            txt = p.read_text(encoding="utf-8", errors="ignore")
        except Exception:  # noqa: BLE001
            continue
        rel = p.relative_to(ROOT).as_posix()
        low = txt.lower()
        if banned_name in low:
            name_hits.append(rel)
        if banned_domain in low:
            domain_hits.append(rel)
        if p.suffix.lower() in {".py", ".html", ".js", ".css", ".md"} and ("\u2014" in txt or "\u2013" in txt):
            dash_hits.append(rel)
        if AUTHOR in txt:
            author_hits.append(rel)
    g.check("blind-CV: zero first-name matches", not name_hits, f"hits={name_hits}")
    g.check("blind-CV: zero personal-domain matches", not domain_hits, f"hits={domain_hits}")
    g.check("blind-CV: zero em/en dashes in prose and code", not dash_hits, f"hits={dash_hits}")
    g.check("blind-CV: author line present", len(author_hits) >= 2, f"files={author_hits[:6]}")


def gate_js_syntax(g: Gates):
    try:
        r = subprocess.run(["node", "--check", str(WEB / "app.js")], capture_output=True, text=True, timeout=60)
        g.check("js: node --check web/app.js", r.returncode == 0, (r.stderr or "").strip()[:300])
        r3 = subprocess.run(["node", "--check", str(WEB / "scenes3d.js")], capture_output=True, text=True, timeout=60)
        g.check("js: node --check web/scenes3d.js", r3.returncode == 0, (r3.stderr or "").strip()[:300])
    except FileNotFoundError:
        g.check("js: node available", False, "node not found on PATH")
    try:
        r2 = subprocess.run([sys.executable, "-m", "py_compile", str(ROOT / "modal_pipeline.py"), str(ROOT / "modal_serve.py")], capture_output=True, text=True, timeout=60)
        g.check("py: modal_pipeline.py + modal_serve.py compile", r2.returncode == 0, (r2.stderr or "").strip()[:300])
    except Exception as e:  # noqa: BLE001
        g.check("py: compile", False, str(e))


def gate_html_assets(g: Gates):
    html = (WEB / "index.html").read_text(encoding="utf-8")
    for asset in ("vendor/plotly-2.35.2.min.js", "vendor/three.min.js", "vendor/OrbitControls.js", "styles.css", "app.js", "scenes3d.js", "data/bundle.js", "data/sstr2_fold.js"):
        g.check(f"html: references {asset}", asset in html)
        g.check(f"asset exists: {asset}", (WEB / asset).exists())
    g.check("html: title present", "NET-ImmunoAtlas" in html)
    g.check("html: blind-safe author pill", ("A. Z. Abdelaal, MBBCh, PGD" in html) and ("github.com/DrGM87" in html))


def gate_live(g: Gates, base: str):
    base = base.rstrip("/")

    def get(path: str):
        with urllib.request.urlopen(base + path, timeout=60) as r:
            return r.status, r.read()

    try:
        st, body = get("/")
        g.check("live: GET / returns 200", st == 200 and b"NET-ImmunoAtlas" in body, f"status={st} bytes={len(body)}")
    except Exception as e:  # noqa: BLE001
        g.check("live: GET / returns 200", False, repr(e))
    try:
        st, body = get("/api/health")
        j = json.loads(body)
        g.check("live: /api/health ok", st == 200 and j.get("status") == "ok", json.dumps(j)[:200])
    except Exception as e:  # noqa: BLE001
        g.check("live: /api/health ok", False, repr(e))
    try:
        payload = json.dumps({"sequence": "ALVHWPFGK", "allele": "HLA-A*02:01"}).encode()
        req = urllib.request.Request(base + "/api/score-peptide", data=payload, headers={"Content-Type": "application/json"}, method="POST")
        with urllib.request.urlopen(req, timeout=120) as r:
            st = r.status
            j = json.loads(r.read())
        ok = st == 200 and j.get("sequence") == "ALVHWPFGK" and isinstance(j.get("epirank_score"), (int, float))
        g.check("live: POST /api/score-peptide ALVHWPFGK", ok, json.dumps(j)[:240])
    except Exception as e:  # noqa: BLE001
        g.check("live: POST /api/score-peptide ALVHWPFGK", False, repr(e))
    try:
        st, body = get("/data/sstr2_epirank.json")
        j = json.loads(body)
        g.check("live: /data/sstr2_epirank.json served", st == 200 and len(j.get("sstr2_peptides", [])) >= 100, f"bytes={len(body)}")
    except Exception as e:  # noqa: BLE001
        g.check("live: /data/sstr2_epirank.json served", False, repr(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", default="")
    args = ap.parse_args()

    g = Gates()
    print("NET-ImmunoAtlas verification gate")
    print("=" * 60)
    gate_json_integrity(g)
    gate_blind_cv(g)
    gate_js_syntax(g)
    gate_html_assets(g)
    if args.url:
        gate_live(g, args.url)
    print("=" * 60)
    n_pass = sum(1 for r in g.results if r[1])
    print(f"{n_pass}/{len(g.results)} assertions passed")
    if g.ok:
        print("ALL GATES PASSED")
        return 0
    print("GATES FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
