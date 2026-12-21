"""Local enrichment computations for NET-ImmunoAtlas: HLA population coverage and human-proteome uniqueness.

Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87

Reads:  web/data/sstr2_epirank.json, an extracted IEDB Population Coverage 3.0.2 package, UniProt FASTA (downloaded once).
Writes: web/data/population_coverage.json, web/data/proteome_uniqueness.json

How to get the IEDB frequency table (one time):
  1. Download https://downloads.iedb.org/tools/population/LATEST/IEDB_Population_Coverage-3.0.2.tar.gz
  2. Extract it to <temp>/popcov, so that this file exists:
       <temp>/popcov/population_coverage/population_coverage_pickle/population_genotype_map.p
     (<temp> is Python's tempfile.gettempdir(); on Windows usually C:/Users/<you>/AppData/Local/Temp)

Run:  python compute_local_enrich.py
"""
from __future__ import annotations

import json
import pickle
import tempfile
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "web" / "data"
TMP = Path(tempfile.gettempdir())
UA = {"User-Agent": "Mozilla/5.0 (research; github.com/DrGM87)"}
POPS = ["World", "Europe", "Asian", "Black", "Hispanic"]
POPCOV_PICKLE = TMP / "popcov" / "population_coverage" / "population_coverage_pickle" / "population_genotype_map.p"


# --------------------------------------------------------------------------- population coverage
def locus_dist(rows, hits):
    g = [(a, float(f)) for a, f in rows]
    tot = sum(f for _, f in g)
    if tot > 1:
        g = [(a, f / tot) for a, f in g]
    elif tot < 1:
        g = g + [("UNKNOWN", 1 - tot)]
    dist = {}
    for i, (ai, gi) in enumerate(g):
        hi = hits.get(ai, 0)
        for j, (aj, gj) in enumerate(g):
            hj = hits.get(aj, 0)
            k = hi if i == j else hi + hj
            dist[k] = dist.get(k, 0) + gi * gj
    return dist


def convolve(d1, d2):
    out = {}
    for k1, p1 in d1.items():
        for k2, p2 in d2.items():
            out[k1 + k2] = out.get(k1 + k2, 0) + p1 * p2
    return out


def coverage(pop_obj, allele_lists):
    hits = {}
    for al in allele_lists:
        for a in set(al):
            hits[a] = hits.get(a, 0) + 1
    comb = None
    for locus, rows in pop_obj.items():
        if locus not in ("HLA-A", "HLA-B", "HLA-C"):
            continue
        d = locus_dist(rows, hits)
        comb = d if comb is None else convolve(comb, d)
    cov = 1 - comb.get(0, 0.0)
    avg = sum(k * p for k, p in comb.items())
    return round(cov * 100, 1), round(avg, 2)


def build_popcov():
    if not POPCOV_PICKLE.exists():
        raise SystemExit(
            "IEDB population coverage table not found at " + str(POPCOV_PICKLE) +
            ". Download IEDB_Population_Coverage-3.0.2.tar.gz from downloads.iedb.org/tools/population/LATEST and extract it to " +
            str(TMP / "popcov") + " (see the module docstring)."
        )
    epi = json.loads((DATA / "sstr2_epirank.json").read_text(encoding="utf-8"))
    hla = epi["meta"]["hla_panel"]
    pk = pickle.load(open(POPCOV_PICKLE, "rb"), encoding="latin1")["I"]

    def restricted(p):
        aff = p.get("affinities_nm") or []
        return [hla[i] for i, v in enumerate(aff) if v and v < 500]

    top_payload = sorted(epi["peptides"], key=lambda p: -p["epirank"])[:20]
    rows = []
    for p in top_payload:
        al = restricted(p)
        r = {"peptide": p["peptide"], "gene": p["gene"], "epirank": round(p["epirank"], 1),
             "alleles": al, "n_alleles": len(al), "cov": {}, "avg": {}}
        for pop in POPS:
            c, a = coverage(pk[pop], [al])
            r["cov"][pop] = c
            r["avg"][pop] = a
        rows.append(r)

    sstr2_top = sorted(epi["sstr2_peptides"], key=lambda p: -p["epirank"])[:10]
    sets = {}
    for name, seq in (("top20_all", top_payload), ("sstr2_top10", sstr2_top)):
        lists = [restricted(p) for p in seq]
        sets[name] = {"peptide": [p["peptide"] for p in seq], "cov": {}, "avg": {}}
        for pop in POPS:
            c, a = coverage(pk[pop], lists)
            sets[name]["cov"][pop] = c
            sets[name]["avg"][pop] = a

    out = {
        "meta": {
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "method": "IEDB Population Coverage 3.0.2 algorithm (Bui et al. 2006) applied to the AFND genotype frequencies shipped with that package; run locally, not on IEDB servers",
            "restriction_rule": "allele counted as restricting when MHCflurry predicted IC50 < 500 nM (the same threshold as HLA promiscuity)",
            "populations": POPS,
        },
        "top20": rows,
        "sets": sets,
    }
    (DATA / "population_coverage.json").write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
    print("popcov: top20 world coverage", sets["top20_all"]["cov"], "| sstr2 top10", sets["sstr2_top10"]["cov"])


# --------------------------------------------------------------------------- proteome uniqueness
def fetch_proteome() -> Path:
    fa = TMP / "human_reviewed.fasta"
    if fa.exists() and fa.stat().st_size > 5_000_000:
        return fa
    url = ("https://rest.uniprot.org/uniprotkb/stream?format=fasta&query="
           "%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29")
    print("downloading reviewed human proteome ...", flush=True)
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=300) as r, open(fa, "wb") as fh:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
    print("downloaded", fa.stat().st_size // (1 << 20), "MB", flush=True)
    return fa


def build_uniqueness():
    epi = json.loads((DATA / "sstr2_epirank.json").read_text(encoding="utf-8"))
    pep_gene = {}
    for k in ("peptides", "sstr2_peptides"):
        for p in epi.get(k, []):
            pep_gene.setdefault(p["peptide"], p["gene"])

    def core_of(seq):
        if len(seq) <= 9:
            return seq
        st = (len(seq) - 9) // 2
        return seq[st:st + 9]

    cores = {}
    for seq in pep_gene:
        cores.setdefault(core_of(seq), []).append(seq)
    lens = sorted({len(c) for c in cores})
    by_len = {L: set(c for c in cores if len(c) == L) for L in lens}

    fa = fetch_proteome()
    n_prot = 0
    hits = {c: set() for c in cores}
    cur_gn = ""
    cur_acc = ""
    seq_parts = []

    def flush(seq):
        nonlocal n_prot
        n_prot += 1
        for L in lens:
            cs = by_len[L]
            if len(cs) == 0:
                continue
            for i in range(0, len(seq) - L + 1):
                sub = seq[i:i + L]
                if sub in cs:
                    hits[sub].add((cur_acc, cur_gn))

    with open(fa, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if seq_parts:
                    flush("".join(seq_parts))
                parts = line.split("|")
                cur_acc = parts[1] if len(parts) > 2 else parts[0][1:].split()[0]
                gn = ""
                for tok in line.split():
                    if tok.startswith("GN="):
                        gn = tok[3:]
                        break
                cur_gn = gn
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        if seq_parts:
            flush("".join(seq_parts))

    out_map = {}
    zero = 0
    for seq, gene in pep_gene.items():
        c = core_of(seq)
        other = {p for p in hits.get(c, set()) if p[1] != gene}
        out_map[seq] = [len(other), sorted({gn for _, gn in other if gn})[:6]]
        if len(other) == 0:
            zero += 1
    out = {
        "meta": {
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "proteome": "UniProtKB Swiss-Prot human reviewed (" + str(n_prot) + " proteins)",
            "definition": "for each peptide: [number of OTHER human proteins whose sequence contains the peptide's central 9-mer (or the 8-mer itself for 8-mers), excluding proteins from the peptide's own gene; top matching gene symbols]",
            "n_peptides": len(pep_gene), "n_zero_other": zero,
        },
        "map": out_map,
    }
    (DATA / "proteome_uniqueness.json").write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
    print("uniqueness:", len(pep_gene), "peptides;", zero, "have no other human protein carrying the core")


if __name__ == "__main__":
    build_popcov()
    build_uniqueness()
