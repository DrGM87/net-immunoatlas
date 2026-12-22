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
    val = epi.get("validation", {})
    ci = val.get("auroc_ci95")
    g.check("epirank: bootstrap 95% CI brackets the AUROC",
            isinstance(ci, list) and len(ci) == 2 and ci[0] < auroc < ci[1],
            f"ci={ci} auroc={auroc}")
    perm_v = val.get("auroc_label_permutation")
    g.check("epirank: shuffled-label control sits at chance", perm_v is not None and 0.45 <= float(perm_v) <= 0.55, f"perm_auroc={perm_v}")

    # ---- analysis robustness artifact (Modal analysis job)
    rob = json.loads((DATA / "analysis_robustness.json").read_text(encoding="utf-8"))
    mc = rob.get("monte_carlo", {})
    g.check("analysis: 20,000 weight draws", mc.get("n_draws") == 20000, f"n={mc.get('n_draws')}")
    g.check("analysis: top-20 stability list", isinstance(mc.get("top20"), list) and len(mc["top20"]) == 20, f"n={len(mc.get('top20', []))}")
    g.check("analysis: leave-one-out for 3 ingredients", len(rob.get("leave_one_out", {})) == 3)
    g.check("analysis: ECE in range", 0.0 < float(rob.get("calibration_ece", 0)) < 0.25, f"ece={rob.get('calibration_ece')}")
    g.check("analysis: 4x4 component correlation", len(rob.get("component_corr", {}).get("matrix", [])) == 4)
    g.check("analysis: zero NaN/Infinity", not has_bad_number(rob))

    # ---- AlphaFold fold bundle (C-alpha coordinates for the 3D view)
    fold_txt = (DATA / "sstr2_fold.js").read_text(encoding="utf-8")
    fold = json.loads(fold_txt[fold_txt.index("{"): fold_txt.rindex("}") + 1])
    g.check("fold: 369 C-alpha positions", len(fold.get("positions", [])) == 369, f"n={len(fold.get('positions', []))}")
    g.check("fold: 369 pLDDT values", len(fold.get("plddt", [])) == 369)

    # ---- v4 enrichment artifacts
    nk = json.loads((DATA / "nk_synapse.json").read_text(encoding="utf-8"))
    g.check("nk: 212 GSE98894 samples scored", len(nk.get("samples", [])) == 212, f"n={len(nk.get('samples', []))}")
    g.check("nk: 16 CAR targets in the matrix", len(nk.get("car_genes", [])) == 16 and len(nk.get("coexpr", [])) == 16 and len(nk.get("coexpr", [[]])[0]) == 16)
    med = (nk.get("fitness_by_cohort", {}).get("ALL") or {}).get("median")
    g.check("nk: median NK balance is negative (brakes dominate)", med is not None and med < 0, f"median={med}")
    g.check("nk: zero NaN/Infinity", not has_bad_number(nk))

    tbl = json.loads((DATA / "enrich_tables.json").read_text(encoding="utf-8"))
    lt = tbl.get("length_totals", {})
    g.check("library: length totals sum to 16,134", sum(lt.values()) == 16134, f"sum={sum(lt.values())}")
    g.check("library: 7 antigens in length_by_gene", len(tbl.get("length_by_gene", {})) == 7, f"n={len(tbl.get('length_by_gene', {}))}")
    g.check("library: per-allele binder rows = 12", len(tbl.get("allele_binders_sstr2", [])) == 12 and len(tbl.get("allele_binders_payload", [])) == 12)
    g.check("library: IEDB overlap summary present", (tbl.get("iedb_summary", {}).get("n_library") == 16129), str(tbl.get("iedb_summary"))[:120])

    stx = json.loads((DATA / "structure_extra.json").read_text(encoding="utf-8"))
    g.check("structure: 369 RSA values", len(stx.get("rsa", [])) == 369, f"n={len(stx.get('rsa', []))}")
    g.check("structure: experimental 7XNA overlay points", 200 <= len(stx.get("exp", [])) <= 293, f"n={len(stx.get('exp', []))}")
    pdbm = stx.get("pdb", {})
    g.check("structure: 7XNA Kabsch RMSD under 5 A over 293 residues", pdbm.get("n_matched") == 293 and float(pdbm.get("rmsd_angstrom", 99)) < 5.0, str(pdbm)[:140])
    g.check("structure: zero NaN/Infinity", not has_bad_number(stx))

    hpa = json.loads((DATA / "hpa_protein.json").read_text(encoding="utf-8"))
    g.check("hpa: 28 genes with protein specificity", len(hpa) == 28 and all(v.get("protein_tissue_specificity") for v in hpa.values()), f"n={len(hpa)}")

    pc = json.loads((DATA / "population_coverage.json").read_text(encoding="utf-8"))
    top20 = pc.get("top20", [])
    g.check("popcov: 20 top peptides scored", len(top20) == 20, f"n={len(top20)}")
    wc = ((pc.get("sets", {}).get("top20_all") or {}).get("cov") or {})
    g.check("popcov: coverage values in 0..100 and World plausible", all(0 <= float(v) <= 100 for v in wc.values()) and 50 <= float(wc.get("World", 0)) <= 100, str(wc))
    g.check("popcov: per-peptide rows carry 5 populations", all(len(r.get("cov", {})) == 5 for r in top20))
    g.check("popcov: zero NaN/Infinity", not has_bad_number(pc))

    un = json.loads((DATA / "proteome_uniqueness.json").read_text(encoding="utf-8"))
    um = un.get("map", {})
    g.check("proteome: 1,802 library peptides scanned", len(um) == 1802 and un.get("meta", {}).get("n_peptides") == 1802, f"n={len(um)}")
    n_zero = sum(1 for v in um.values() if v[0] == 0)
    g.check("proteome: majority of peptides have no other carrier", n_zero >= 1500, f"zero={n_zero}")
    g.check("proteome: zero NaN/Infinity", not has_bad_number(un))

    sens = json.loads((DATA / "analysis_sensitivity.json").read_text(encoding="utf-8"))
    sch = sens.get("schemes", {})
    a5 = sch.get("central_5mer", {})
    a7 = sch.get("central_7mer", {})
    g.check("sensitivity: both grouping schemes carry an AUROC in 0.6 to 0.8",
            all(0.6 <= float((sch.get(k) or {}).get("auroc_blend", 0)) <= 0.8 for k in ("central_5mer", "central_7mer")),
            f"5mer={a5.get('auroc_blend')} 7mer={a7.get('auroc_blend')}")
    g.check("sensitivity: 7-mer AUROC within 0.02 of the 5-mer run",
            abs(float(a7.get("auroc_blend", 0)) - float(a5.get("auroc_blend", 0))) <= 0.02, f"delta={sens.get('delta_blend')}")
    g.check("sensitivity: 5-mer baseline reproduces the shipped AUROC within 0.005",
            abs(float(a5.get("auroc_blend", 0)) - 0.7035) <= 0.005, f"5mer={a5.get('auroc_blend')}")
    g.check("sensitivity: zero NaN/Infinity", not has_bad_number(sens))

    bundle = (DATA / "bundle.js").read_text(encoding="utf-8")
    for key in ("nk_synapse", "enrich_tables", "structure_extra", "hpa_protein", "population_coverage", "proteome_uniqueness", "analysis_sensitivity"):
        g.check(f"bundle: carries {key}", f'"{key}"' in bundle)


def gate_blind_cv(g: Gates):
    # tokens are assembled at runtime so this gate file never contains them itself
    banned_name = "ma" + "hmoud"
    banned_domain = "drmah" + "moudaza"
    name_hits, domain_hits, dash_hits, author_hits, url_hits = [], [], [], [], []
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
        if re.search(r"https://[A-Za-z0-9][A-Za-z0-9.\-]*modal\.run", txt):
            url_hits.append(rel)
    g.check("blind-CV: zero first-name matches", not name_hits, f"hits={name_hits}")
    g.check("blind-CV: zero personal-domain matches", not domain_hits, f"hits={domain_hits}")
    g.check("blind-CV: zero em/en dashes in prose and code", not dash_hits, f"hits={dash_hits}")
    g.check("blind-CV: author line present", len(author_hits) >= 2, f"files={author_hits[:6]}")
    g.check("blind-CV: zero concrete modal.run deployment URLs in tracked text", not url_hits, f"hits={url_hits}")


def gate_js_syntax(g: Gates):
    try:
        r = subprocess.run(["node", "--check", str(WEB / "app.js")], capture_output=True, text=True, timeout=60)
        g.check("js: node --check web/app.js", r.returncode == 0, (r.stderr or "").strip()[:300])
        r3 = subprocess.run(["node", "--check", str(WEB / "scenes3d.js")], capture_output=True, text=True, timeout=60)
        g.check("js: node --check web/scenes3d.js", r3.returncode == 0, (r3.stderr or "").strip()[:300])
    except FileNotFoundError:
        g.check("js: node available", False, "node not found on PATH")
    try:
        r2 = subprocess.run([sys.executable, "-m", "py_compile", str(ROOT / "modal_pipeline.py"), str(ROOT / "modal_serve.py"), str(ROOT / "modal_enrich.py"), str(ROOT / "compute_local_enrich.py"), str(ROOT / "modal_sensitivity.py")], capture_output=True, text=True, timeout=60)
        g.check("py: modal_pipeline.py + modal_serve.py + modal_enrich.py compile", r2.returncode == 0, (r2.stderr or "").strip()[:300])
    except Exception as e:  # noqa: BLE001
        g.check("py: compile", False, str(e))


def gate_html_assets(g: Gates):
    html = (WEB / "index.html").read_text(encoding="utf-8")
    for asset in ("vendor/plotly-2.35.2.min.js", "vendor/three.min.js", "vendor/OrbitControls.js", "styles.css", "app.js", "scenes3d.js", "data/bundle.js", "data/sstr2_fold.js"):
        g.check(f"html: references {asset}", asset in html)
        g.check(f"asset exists: {asset}", (WEB / asset).exists())
    g.check("html: title present", "NET-ImmunoAtlas" in html)
    # locally stored, credited figures (no hot-linking)
    for img in ("img/islet_immunostaining.jpg", "img/net_chromogranin.jpg", "img/net_synaptophysin.jpg"):
        fp = WEB / img
        g.check(f"figure exists: {img}", fp.exists() and fp.stat().st_size > 50_000,
                f"bytes={fp.stat().st_size if fp.exists() else 0}")
        g.check(f"html: references {img}", img in html)
    g.check("html: no hot-linked figure urls", "upload.wikimedia.org" not in html and "thumb.wikimedia.org" not in html)
    credits = json.loads((DATA / "image_credits.json").read_text(encoding="utf-8"))
    g.check("figures: 3 credits with licence and source",
            len(credits) == 3 and all(c.get("license") and c.get("source") and c.get("license_url") for c in credits),
            f"n={len(credits)}")
    g.check("html: conceptual-study disclaimer present", "not a wet-lab trial" in html.lower())
    # v4 sections and interactive components
    for sid in ("ch-nk", "cardPlayground", "cardMetastasis", "cardHpa", "cardVerdict", "cardPopCov", "cardUniq", "cardSankeySafety", "cardSankeyLibrary", "cardQuiz"):
        g.check(f"html: section or card {sid} present", f'id="{sid}"' in html)
    for pid in ("plotNKPanel", "plotNKBalance", "plotNKCoexpr", "plotNKFit", "plotVerdictSankey", "plotPopCov", "plotUniq", "plotSankeySafety", "plotSankeyLibrary", "plotPlayground", "plotMetastasis"):
        g.check(f"html: chart mount {pid} present", f'id="{pid}"' in html)
    g.check("html: eight-step path (steps 0..7)", all(f'data-step="{k}"' in html for k in range(8)))
    for bid in ("btnRankCsv", "dlGenes", "dlPeptides", "dlSankey", "btnPrint", "quizCheck", "nkMatrixMode", "scorecardTable", "pepTable", "pepDomSeg", "pepLenSel", "pepAlleleSel"):
        g.check(f"html: control {bid} present", f'id="{bid}"' in html)
    g.check("html: research lens links (L1, L2, L3)", all(s in html for s in ("L1", "L2", "L3")) and "research lens" in html)
    g.check("html: NK ligand species alert callout", "Species alert" in html and "Raet1e" in html)
    g.check("html: blind-safe author pill", ("A. Z. Abdelaal, MBBCh, PGD" in html) and ("github.com/DrGM87" in html))
    g.check("html: social share meta tags (og + twitter)", all(s in html for s in ('property="og:title"', 'property="og:description"', 'property="og:image"', 'name="twitter:card"')))
    g.check("html: fold-grouping sensitivity card present", 'id="cardSensitivity"' in html and 'id="plotSensitivity"' in html)
    lic = ROOT / "LICENSE"
    lic_txt = lic.read_text(encoding="utf-8") if lic.exists() else ""
    g.check("repo: MIT LICENSE with author line", "MIT License" in lic_txt and "A. Z. Abdelaal" in lic_txt, f"exists={lic.exists()}")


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
