"""Open Targets 26.09 direct association/tractability, adaptive ClinVar P10253 allele audit, and 4-cohort human Pompe functional genomics audit."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import (
    false_discovery_control,
    mannwhitneyu,
    spearmanr,
    t as t_dist,
    ttest_ind,
    ttest_rel,
    wilcoxon,
)

from primary import CACHE, ROOT, eutil, fetch, fmt_dec, uniprot_sequence

PANEL_GENES = [
    "GAA",
    "GYS1",
    "GBE1",
    "AGL",
    "LAMP1",
    "LAMP2",
    "TFEB",
    "MTOR",
    "IGF2R",
    "GNPTAB",
    "M6PR",
    "SQSTM1",
    "BECN1",
    "CTSD",
    "CTSB",
    "GANAB",
    "GANC",
    "MGAM",
    "SI",
    "GBA1",
    "UGCG",
    "HSP90AA1",
    "HSPA5",
    "ACE",
]

PANEL_ROLES = {
    "GAA": "Primary target (lysosomal acid alpha-glucosidase)",
    "GYS1": "Glycogen synthesis (SRT target, MZE001)",
    "GBE1": "Glycogen branching enzyme",
    "AGL": "Cytosolic glycogen debranching enzyme",
    "LAMP1": "Lysosomal membrane glycoprotein 1",
    "LAMP2": "Lysosomal membrane glycoprotein 2 (Danon comparator)",
    "TFEB": "Master lysosomal biogenesis transcription factor",
    "MTOR": "Nutrient-sensing kinase / TFEB regulator",
    "IGF2R": "CI-M6PR receptor for ERT cellular uptake",
    "GNPTAB": "GlcNAc-1-phosphotransferase (M6P tagging)",
    "M6PR": "Cation-dependent M6P receptor",
    "SQSTM1": "Autophagy cargo receptor (p62)",
    "BECN1": "Autophagosome nucleation regulator",
    "CTSD": "Lysosomal aspartyl protease (cathepsin D)",
    "CTSB": "Lysosomal cysteine protease (cathepsin B)",
    "GANAB": "ER alpha-glucosidase II (off-target GH31)",
    "GANC": "Neutral alpha-glucosidase C (off-target GH31)",
    "MGAM": "Intestinal maltase-glucoamylase (off-target GH31)",
    "SI": "Intestinal sucrase-isomaltase (off-target GH31)",
    "GBA1": "Lysosomal glucocerebrosidase (Gaucher off-target)",
    "UGCG": "Glucosylceramide synthase (miglustat off-target)",
    "HSP90AA1": "Cytosolic folding chaperone (Hsp90)",
    "HSPA5": "ER folding chaperone (BiP/GRP78)",
    "ACE": "Known Pompe clinical modifier gene",
}

CORE_PATHWAY_SET = [
    "GAA", "GYS1", "GBE1", "AGL", "LAMP1", "LAMP2", "TFEB", "MTOR",
    "IGF2R", "GNPTAB", "M6PR", "SQSTM1", "BECN1", "CTSD", "CTSB",
    "GBA1", "UGCG", "HSP90AA1", "HSPA5", "ACE",
]

OT_DISEASES = [
    ("MONDO_0009290", "glycogen storage disease II (Pompe disease)"),
    ("MONDO_0002412", "disorder of glycogen metabolism"),
    ("MONDO_0018150", "Gaucher disease"),
]

# GAA structural domains aligned to UniProt P10253 (Roig-Zamboni et al., Nat Commun 2017, PMID 29061980)
GAA_DOMAINS: dict[str, tuple[int, int]] = {
    "Signal/propeptide (1-80)": (1, 80),
    "N-terminal trefoil P-domain (81-136)": (81, 136),
    "N-terminal beta-sheet (137-346)": (137, 346),
    "GH31 catalytic barrel (347-726)": (347, 726),
    "Proximal C-terminal beta-sheet (727-820)": (727, 820),
    "Distal C-terminal beta-sheet (821-952)": (821, 952),
}

GAA_SUBREGIONS: dict[str, tuple[int, int]] = {
    "Full length (1-952)": (1, 952),
    "Crystallized mature chain (81-952)": (81, 952),
    **GAA_DOMAINS,
    "Catalytic insert 1 (444-491)": (444, 491),
    "Catalytic insert 2 (521-568)": (521, 568),
}

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty CSV {path.name}")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as handle:
        w = csv.DictWriter(handle, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------------------
# 1. Open Targets 26.09 Direct Association Scores & Tractability
# ---------------------------------------------------------------------------
def run_open_targets() -> list[dict[str, Any]]:
    gql_url = "https://api.platform.opentargets.org/api/v4/graphql"

    def gql(query: str, name: str, variables: dict | None = None) -> dict:
        body: dict[str, Any] = {"query": query}
        if variables:
            body["variables"] = variables
        payload = json.loads(fetch(gql_url, f"ot/{name}.json", post=body).read_text(encoding="utf-8"))
        if payload.get("errors"):
            raise RuntimeError(f"Open Targets GraphQL error in {name}: {payload['errors']}")
        return payload["data"]

    ver = gql("{ meta { dataVersion { year month iteration } } }", "meta")["meta"]["dataVersion"]
    release = f"{ver['year']}.{int(ver['month']):02d}"

    # Resolve Ensembl IDs deterministically via Open Targets search
    ens_map: dict[str, str] = {}
    q_sym = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 5}) {
        hits { id name object { ... on Target { id approvedSymbol } } }
      }
    }
    """
    for sym in PANEL_GENES:
        res = gql(q_sym, f"sym_{sym}", {"q": sym})["search"]["hits"]
        hit = next((h["id"] for h in res if (h.get("object") or {}).get("approvedSymbol") == sym), None)
        if not hit:
            raise ValueError(f"Could not resolve Open Targets Ensembl ID for {sym}")
        ens_map[sym] = hit

    ids = [ens_map[g] for g in PANEL_GENES]
    q_tract = """
    query($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        approvedName
        tractability { label modality value }
      }
    }
    """
    t_info = {
        t["id"]: t
        for t in gql(q_tract, "tractability_24", {"ids": ids})["targets"]
    }
    assert set(PANEL_GENES) == {t["approvedSymbol"] for t in t_info.values()}

    evidence_query = """
    query($id: String!, $diseases: [String!]!) {
      target(ensemblId: $id) {
        evidences(efoIds: $diseases, datasourceIds: ["clinical_precedence"], size: 100) {
          count rows { datasourceId drug { name } }
        }
      }
    }
    """
    evidence = gql(evidence_query, "ugcg_pompe_clinical_precedence",
                   {"id": ens_map["UGCG"], "diseases": ["MONDO_0009290"]})["target"]["evidences"]
    assert evidence["count"] == len(evidence["rows"])
    miglustat_rows = sum(r["drug"]["name"].lower() == "miglustat" for r in evidence["rows"])

    rows: list[dict[str, Any]] = []
    for dis_id, dis_label in OT_DISEASES:
        q_dis = """
        query($efoId: String!) {
          disease(efoId: $efoId) {
            id
            name
            associatedTargets(enableIndirect: false, page: {index: 0, size: 1}) { count }
          }
        }
        """
        d_meta = gql(q_dis, f"dis_{dis_id}", {"efoId": dis_id})["disease"]
        total_direct = d_meta["associatedTargets"]["count"]

        # Direct targets(ensemblIds: $ids) query with BFilter -> ZERO pagination loss
        q_assoc = """
        query($ids: [String!]!, $bfilter: String!) {
          targets(ensemblIds: $ids) {
            id
            approvedSymbol
            associatedDiseases(enableIndirect: false, BFilter: $bfilter, page: {index: 0, size: 100}) {
              count
              rows {
                disease { id name }
                score
                datatypeScores { id score }
              }
            }
          }
        }
        """
        assoc_data = gql(q_assoc, f"assoc_{dis_id}", {"ids": ids, "bfilter": dis_id})["targets"]
        hit_map: dict[str, dict[str, Any]] = {}
        for item in assoc_data:
            ad = item["associatedDiseases"]
            assert ad["count"] == len(ad["rows"]), f"Pagination truncation on {item['id']} for {dis_id}"
            for r in ad["rows"]:
                if r["disease"]["id"] == dis_id:
                    dt_scores = {d["id"]: d["score"] for d in (r.get("datatypeScores") or [])}
                    hit_map[item["id"]] = {
                        "overall_score": r["score"],
                        "genetic_association": dt_scores.get("genetic_association", 0.0),
                        "clinical": dt_scores.get("clinical", 0.0),
                        "literature": dt_scores.get("literature", 0.0),
                        "animal_model": dt_scores.get("animal_model", 0.0),
                        "rna_expression": dt_scores.get("rna_expression", 0.0),
                    }

        for sym in PANEL_GENES:
            eid = ens_map[sym]
            t = t_info[eid]
            tract = t.get("tractability") or []
            mod_labels = {
                m: "|".join(x["label"] for x in tract if x.get("value") and x.get("modality") == m)
                for m in ("SM", "AB", "PR", "OC")
            }
            h = hit_map.get(eid)
            rows.append(
                {
                    "release": release,
                    "gene": sym,
                    "ensembl_id": eid,
                    "panel_role": PANEL_ROLES[sym],
                    "disease_id": dis_id,
                    "disease_name": d_meta["name"],
                    "total_direct_targets": total_direct,
                    "has_direct_association": h is not None,
                    "overall_score": h["overall_score"] if h else 0.0,
                    "genetic_association_score": h["genetic_association"] if h else 0.0,
                    "miglustat_clinical_precedence_rows": miglustat_rows if sym == "UGCG" and dis_id == "MONDO_0009290" else "",
                    "clinical_score": h["clinical"] if h else 0.0,
                    "literature_score": h["literature"] if h else 0.0,
                    "animal_model_score": h["animal_model"] if h else 0.0,
                    "tractability_SM": mod_labels["SM"],
                    "tractability_AB": mod_labels["AB"],
                    "tractability_PR": mod_labels["PR"],
                    "tractability_OC": mod_labels["OC"],
                }
            )

    write_csv(ROOT / "gaa_open_targets.csv", rows)
    pompe_hits = [r for r in rows if r["disease_id"] == "MONDO_0009290" and r["has_direct_association"]]
    print(f"Open Targets {release}: exported {len(rows)} target-disease rows ({len(pompe_hits)} direct Pompe hits out of 24 panel genes).")
    return rows


# ---------------------------------------------------------------------------
# 2. Adaptive Paginated ClinVar Audit Verified Against UniProt P10253 (952 aa)
# ---------------------------------------------------------------------------
def _clinvar_esummary_adaptive(batch: list[str]) -> dict[str, dict]:
    """Fetch ClinVar esummary for <=50 IDs with recursive bisection if NCBI drops 'result' or any UID."""
    key = hashlib.sha256(",".join(batch).encode("utf-8")).hexdigest()[:16]
    cache_name = f"clinvar/esum_{len(batch)}_{key}.json"
    try:
        raw = json.loads(
            eutil("esummary", cache_name, db="clinvar", id=",".join(batch), retmode="json").read_text(encoding="utf-8")
        )
        res = raw.get("result")
        if not isinstance(res, dict) or set(batch) != set(res.get("uids") or []):
            raise ValueError(f"Incomplete ClinVar esummary result for batch of {len(batch)}")
        return {uid: res[uid] for uid in batch}
    except Exception:
        if len(batch) <= 1:
            raise
        # Remove bad cache file if written
        bad = CACHE / cache_name
        if bad.exists():
            bad.unlink()
        mid = len(batch) // 2
        left = _clinvar_esummary_adaptive(batch[:mid])
        right = _clinvar_esummary_adaptive(batch[mid:])
        left.update(right)
        return left


def run_clinvar() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    seq = uniprot_sequence("P10253")
    assert len(seq) == 952, f"Expected P10253 length 952, got {len(seq)}"
    np_fa = eutil("efetch", "clinvar/NP_000143.2.fa", db="protein", id="NP_000143.2", rettype="fasta", retmode="text").read_text(encoding="utf-8")
    np_seq = "".join(np_fa.splitlines()[1:]).strip()
    assert np_seq == seq, "NP_000143.2 sequence does not match UniProt P10253"

    term = 'GAA[gene] AND "Homo sapiens"[orgn]'
    ids: list[str] = []
    retmax = 250
    total_expected = None
    while True:
        page_idx = len(ids) // retmax
        data = json.loads(
            eutil(
                "esearch",
                f"clinvar/gaa_search_p{page_idx}.json",
                db="clinvar",
                term=term,
                retmode="json",
                retmax=retmax,
                retstart=len(ids),
            ).read_text(encoding="utf-8")
        )["esearchresult"]
        if total_expected is None:
            total_expected = int(data["count"])
        chunk = data.get("idlist") or []
        if not chunk:
            break
        ids.extend(chunk)
        if len(ids) >= total_expected:
            break
    assert len(ids) == len(set(ids)) == total_expected, f"ClinVar pagination mismatch: {len(ids)} vs {total_expected}"

    records: dict[str, dict] = {}
    for start in range(0, len(ids), 50):
        batch = ids[start : start + 50]
        records.update(_clinvar_esummary_adaptive(batch))
    assert len(records) == len(ids)

    strict_labels = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
    p_re = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([^)]+)\)")
    ivs1_re = re.compile(r"c\.-32-13T>G", re.I)

    rows: list[dict[str, Any]] = []
    for uid in ids:
        d = records[uid]
        title = str(d.get("title") or "")
        gc = d.get("germline_classification") or {}
        desc = str(gc.get("description") or "")
        review = str(gc.get("review_status") or "")
        strict_plp = desc in strict_labels
        vset = d.get("variation_set") or []
        genes_list = [g.get("symbol", "") for g in (d.get("genes") or [])]
        single_gaa = len(vset) == 1 and genes_list == ["GAA"]
        is_nm = title.startswith("NM_000152.")
        is_ivs1 = bool(ivs1_re.search(title))

        m = p_re.search(title) if is_nm else None
        consequence = ""
        audit_status = "outside_strict_plp"
        pos: int | None = None
        positions: list[int] = []
        p_hgvs = ""

        if strict_plp:
            if not single_gaa:
                audit_status = "excluded_multigene_or_compound"
            elif m:
                ref3, pos_s, tail = m.group(1), m.group(2), m.group(3)
                p_hgvs = f"p.{ref3}{pos_s}{tail}"
                pos_cand = int(pos_s)
                ref1 = AA3_TO_1.get(ref3, "")
                if 1 <= pos_cand <= 952 and ref1 and seq[pos_cand - 1] == ref1:
                    pos = pos_cand
                    positions = [pos_cand]
                    span = re.match(r"_([A-Z][a-z]{2})(\d+)", tail)
                    if span:
                        end_p = int(span.group(2))
                        if pos_cand <= end_p <= 952 and seq[end_p - 1] == AA3_TO_1.get(span.group(1), ""):
                            positions = list(range(pos_cand, end_p + 1))
                    if tail == "=" or tail == ref3:
                        consequence = "synonymous"
                        audit_status = "mapped_synonymous"
                        positions = []
                    elif re.fullmatch(r"[A-Z][a-z]{2}", tail) and tail in AA3_TO_1 and tail != "Ter" and tail != ref3:
                        consequence = "missense"
                        audit_status = "mapped_missense"
                    elif "Ter" in tail or "*" in tail or "fs" in tail:
                        if ref3 == "Ter" or "ext" in tail:
                            consequence = "stop_loss_or_extension"
                            audit_status = "mapped_stop_loss"
                        else:
                            consequence = "truncating_nonsense_or_frameshift"
                            audit_status = "mapped_truncating"
                    elif any(k in tail for k in ("del", "dup", "ins")):
                        consequence = "inframe_indel"
                        audit_status = "mapped_inframe_indel"
                    elif tail == "?" and pos_cand == 1:
                        consequence = "start_loss"
                        audit_status = "mapped_start_loss"
                    else:
                        consequence = "other_protein_change"
                        audit_status = "mapped_other_protein"
                else:
                    audit_status = "excluded_reference_mismatch"
            else:
                if is_ivs1:
                    consequence = "splice_ivs1_c.-32-13T>G"
                    audit_status = "noncoding_splice_ivs1"
                elif is_nm and re.search(r"c\.[*\-]?\d+[\+\-]\d+", title):
                    consequence = "splice_or_intronic"
                    audit_status = "noncoding_splice_or_intronic"
                elif is_nm and "p.=" in title:
                    consequence = "synonymous"
                    audit_status = "mapped_synonymous_unlocalized"
                elif is_nm and re.search(r"c\.-", title):
                    consequence = "utr5_or_promoter"
                    audit_status = "noncoding_utr_or_promoter"
                elif is_nm:
                    consequence = "coding_without_protein_hgvs"
                    audit_status = "unlocalized_coding_or_cnv"
                else:
                    consequence = "structural_or_non_nm000152"
                    audit_status = "excluded_non_nm000152_or_cnv"

        domain = next((k for k, (lo, hi) in GAA_DOMAINS.items() if pos and lo <= pos <= hi), "")
        rows.append(
            {
                "variation_id": uid,
                "accession": str(d.get("accession_version") or ""),
                "title": title,
                "classification": desc,
                "review_status": review,
                "strict_plp": strict_plp,
                "single_gaa": single_gaa,
                "is_c_minus32_13T_G": is_ivs1,
                "audit_status": audit_status,
                "consequence": consequence,
                "protein_hgvs": p_hgvs,
                "position": pos if pos is not None else "",
                "reported_positions": "|".join(map(str, positions)),
                "domain": domain,
            }
        )

    write_csv(ROOT / "gaa_genetic_variants.csv", rows)

    # Domain & baseline tables (exact per-residue denominators)
    strict_rows = [r for r in rows if r["strict_plp"]]
    baseline_rows: list[dict[str, Any]] = []
    for region, (lo, hi) in GAA_SUBREGIONS.items():
        length = hi - lo + 1
        in_reg = [r for r in strict_rows if r["position"] != "" and lo <= int(r["position"]) <= hi]
        miss_reg = [r for r in in_reg if r["consequence"] == "missense"]
        trunc_reg = [r for r in in_reg if r["consequence"] == "truncating_nonsense_or_frameshift"]
        inframe_reg = [r for r in in_reg if r["consequence"] == "inframe_indel"]
        miss_pos = {int(r["position"]) for r in miss_reg}
        any_pos = {
            int(p)
            for r in strict_rows
            if r["reported_positions"]
            for p in r["reported_positions"].split("|")
            if lo <= int(p) <= hi
        }
        unique_miss_changes = {r["protein_hgvs"] for r in miss_reg if r["protein_hgvs"]}
        baseline_rows.append(
            {
                "region": region,
                "start_aa": lo,
                "end_aa": hi,
                "length_aa": length,
                "strict_plp_mapped_records": len(in_reg),
                "missense_records": len(miss_reg),
                "unique_missense_protein_changes": len(unique_miss_changes),
                "truncating_records": len(trunc_reg),
                "inframe_indel_records": len(inframe_reg),
                "missense_positions": len(miss_pos),
                "missense_pos_fraction": len(miss_pos) / length,
                "positions_including_synonymous": len(any_pos | {int(r["position"]) for r in in_reg if r["consequence"] == "synonymous"}),
                "any_clinvar_positions": len(any_pos),
                "any_clinvar_pos_fraction": len(any_pos) / length,
            }
        )
    write_csv(ROOT / "gaa_genetic_baselines.csv", baseline_rows)

    from collections import Counter
    counts_audit = Counter(r["audit_status"] for r in strict_rows)
    ivs1_strict = sum(1 for r in strict_rows if r["is_c_minus32_13T_G"])
    ivs1_all = sum(1 for r in rows if r["is_c_minus32_13T_G"])
    print(f"ClinVar GAA: {len(rows)} total records, {len(strict_rows)} strict P/LP. Audit breakdown: {dict(counts_audit)}")
    print(f"  c.-32-13T>G (IVS1) records: {ivs1_strict} strict P/LP ({ivs1_all} total).")
    print(f"  Full-length P10253 baseline: {baseline_rows[0]['missense_positions']}/952 missense positions ({fmt_dec(100*baseline_rows[0]['missense_pos_fraction'], 2)}%), {baseline_rows[0]['any_clinvar_positions']}/952 any-ClinVar positions ({fmt_dec(100*baseline_rows[0]['any_clinvar_pos_fraction'], 2)}%).")
    return rows, baseline_rows


# ---------------------------------------------------------------------------
# 3. Statistical Engine for Human Pompe GEO Cohorts
# ---------------------------------------------------------------------------
def deseq2_median_of_ratios(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact upstream DESeq2 median-of-ratios size factors (NO GM=1 rescaling)."""
    with np.errstate(divide="ignore"):
        log_c = np.where(counts > 0, np.log(counts), -np.inf)
    log_gm = np.mean(log_c, axis=1)
    valid = np.isfinite(log_gm)
    if valid.sum() < 100:
        raise ValueError(f"Too few positive-across-all-samples genes ({valid.sum()}) for DESeq2 size factors")
    log_ratios = log_c[valid] - log_gm[valid, None]
    sf = np.exp(np.median(log_ratios, axis=0))
    norm = counts / sf[None, :]
    return sf, norm


def _welch_ci(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float, float]:
    """Return diff (x - y), t_stat, p_val, ci_lo, ci_hi using exact Welch-Satterthwaite df."""
    nx, ny = len(x), len(y)
    mx, my = float(np.mean(x)), float(np.mean(y))
    diff = mx - my
    vx = float(np.var(x, ddof=1)) if nx > 1 else 0.0
    vy = float(np.var(y, ddof=1)) if ny > 1 else 0.0
    se = math.sqrt(vx / nx + vy / ny) if (nx > 0 and ny > 0) else 0.0
    if se == 0.0 or (vx == 0.0 and vy == 0.0):
        return diff, 0.0, 1.0, diff, diff
    t_stat, p_val = ttest_ind(x, y, equal_var=False)
    num = (vx / nx + vy / ny) ** 2
    den = ((vx / nx) ** 2 / (nx - 1) if nx > 1 and vx > 0 else 0.0) + (
        (vy / ny) ** 2 / (ny - 1) if ny > 1 and vy > 0 else 0.0
    )
    df = num / den if den > 0 else max(1.0, nx + ny - 2.0)
    crit = float(t_dist.ppf(0.975, df))
    return diff, float(t_stat), float(p_val), diff - crit * se, diff + crit * se


def _paired_ci(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float, float, float]:
    """Return mean_diff (x - y), paired_t, paired_p, ci_lo, ci_hi, exact wilcoxon_p."""
    d = x - y
    n = len(d)
    md = float(np.mean(d))
    sd = float(np.std(d, ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 0 else 0.0
    if se == 0.0:
        return md, 0.0, 1.0, md, md, 1.0
    t_stat, p_val = ttest_rel(x, y)
    crit = float(t_dist.ppf(0.975, n - 1))
    try:
        _, w_p = wilcoxon(d, alternative="two-sided", method="exact")
    except Exception:
        w_p = float("nan")
    return md, float(t_stat), float(p_val), md - crit * se, md + crit * se, float(w_p)


def analyze_contrast(
    contrast_id: str,
    gse: str,
    label: str,
    df_expr: pd.DataFrame,
    case_cols: list[str],
    ctrl_cols: list[str],
    paired_design: bool = False,
    seed: int = 20261207,
    n_perm: int = 10000,
) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    """Run full-matrix Welch/paired/nonparametric DE + BH-FDR + 10,000-iter competitive gene-set permutation."""
    X = df_expr[case_cols].to_numpy(dtype=float)
    Y = df_expr[ctrl_cols].to_numpy(dtype=float)
    genes = df_expr.index.to_numpy(dtype=str)

    # Filter non-finite or completely flat zero-variance rows across all samples
    all_vals = np.hstack([X, Y])
    finite_mask = np.all(np.isfinite(all_vals), axis=1)
    var_mask = np.var(all_vals, axis=1) > 0
    keep = finite_mask & var_mask
    X, Y, genes = X[keep], Y[keep], genes[keep]
    n_bg = len(genes)

    # Vectorized Welch / paired p-values across full background for exact BH-FDR
    log2fc_all = np.mean(X, axis=1) - np.mean(Y, axis=1)
    if paired_design:
        assert X.shape[1] == Y.shape[1]
        diffs = X - Y
        t_all, p_all = ttest_rel(X, Y, axis=1)
        p_all = np.where(np.isfinite(p_all), p_all, 1.0)
        stat_all = np.where(np.isfinite(t_all), t_all, 0.0)
    else:
        t_all, p_all = ttest_ind(X, Y, axis=1, equal_var=False)
        p_all = np.where(np.isfinite(p_all), p_all, 1.0)
        stat_all = np.where(np.isfinite(t_all), t_all, 0.0)
    q_full_all = false_discovery_control(p_all)

    gene_to_idx = {g: i for i, g in enumerate(genes)}

    # Detailed per-gene audit on the 24-gene pre-nominated panel
    panel_rows: list[dict[str, Any]] = []
    panel_pvals: list[float] = []
    panel_row_indices: list[int] = []
    for sym in PANEL_GENES:
        idx = gene_to_idx.get(sym)
        if idx is None:
            panel_rows.append(
                {
                    "contrast_id": contrast_id,
                    "gse": gse,
                    "gene": sym,
                    "detected": False,
                    "n_case": len(case_cols),
                    "n_ctrl": len(ctrl_cols),
                    "paired_design": paired_design,
                    "case_mean": "",
                    "ctrl_mean": "",
                    "log2fc": "",
                    "welch_t": "",
                    "welch_p": "",
                    "welch_ci_lo": "",
                    "welch_ci_hi": "",
                    "mw_u_p": "",
                    "paired_t": "",
                    "paired_p": "",
                    "paired_ci_lo": "",
                    "paired_ci_hi": "",
                    "wilcoxon_p": "",
                    "primary_p": "",
                    "q_full": "",
                    "q_panel": "",
                    "bg_genes": n_bg,
                }
            )
            continue

        xv, yv = X[idx], Y[idx]
        w_diff, w_t, w_p, w_lo, w_hi = _welch_ci(xv, yv)
        try:
            _, mw_p = mannwhitneyu(xv, yv, alternative="two-sided", method="exact")
            mw_p = float(mw_p)
        except Exception:
            mw_p = float("nan")

        if paired_design:
            p_diff, p_t, p_p, p_lo, p_hi, wil_p = _paired_ci(xv, yv)
            primary_p = p_p
        else:
            p_t, p_p, p_lo, p_hi, wil_p = "", "", "", "", ""
            primary_p = w_p

        panel_row_indices.append(len(panel_rows))
        panel_pvals.append(primary_p)
        panel_rows.append(
            {
                "contrast_id": contrast_id,
                "gse": gse,
                "gene": sym,
                "detected": True,
                "n_case": len(case_cols),
                "n_ctrl": len(ctrl_cols),
                "paired_design": paired_design,
                "case_mean": float(np.mean(xv)),
                "ctrl_mean": float(np.mean(yv)),
                "log2fc": w_diff,
                "welch_t": w_t,
                "welch_p": w_p,
                "welch_ci_lo": w_lo,
                "welch_ci_hi": w_hi,
                "mw_u_p": mw_p,
                "paired_t": p_t,
                "paired_p": p_p,
                "paired_ci_lo": p_lo,
                "paired_ci_hi": p_hi,
                "wilcoxon_p": wil_p,
                "primary_p": primary_p,
                "q_full": float(q_full_all[idx]),
                "q_panel": "",
                "bg_genes": n_bg,
            }
        )

    if panel_pvals:
        q_pan = false_discovery_control(panel_pvals)
        for r_idx, qv in zip(panel_row_indices, q_pan):
            panel_rows[r_idx]["q_panel"] = float(qv)

    # Competitive 10,000-iteration fixed-seed gene-set permutation test (mean |log2FC| and signed mean log2FC)
    # Note: competitive permutation samples random gene sets of size k from the expressed background (assumes gene independence).
    set_indices = [gene_to_idx[g] for g in CORE_PATHWAY_SET if g in gene_to_idx]
    k_set = len(set_indices)
    rng = np.random.default_rng(seed)
    obs_signed = float(np.mean(log2fc_all[set_indices])) if k_set else 0.0
    obs_abs = float(np.mean(np.abs(log2fc_all[set_indices]))) if k_set else 0.0
    obs_mean_t = float(np.mean(stat_all[set_indices])) if k_set else 0.0

    # Vectorized sampling without replacement approximated cleanly via independent random choices?
    # Better: exact without-replacement sampling for small k_set (~20) across 10,000 iterations!
    abs_lfc = np.abs(log2fc_all)
    perm_signed = np.empty(n_perm, dtype=float)
    perm_abs = np.empty(n_perm, dtype=float)
    perm_t = np.empty(n_perm, dtype=float)
    for it in range(n_perm):
        draw = rng.choice(n_bg, size=k_set, replace=False)
        perm_signed[it] = np.mean(log2fc_all[draw])
        perm_abs[it] = np.mean(abs_lfc[draw])
        perm_t[it] = np.mean(stat_all[draw])

    p_perm_signed_two = float((np.sum(np.abs(perm_signed) >= abs(obs_signed)) + 1) / (n_perm + 1))
    p_perm_abs_one = float((np.sum(perm_abs >= obs_abs) + 1) / (n_perm + 1))
    p_perm_t_two = float((np.sum(np.abs(perm_t) >= abs(obs_mean_t)) + 1) / (n_perm + 1))

    perm_row = {
        "contrast_id": contrast_id,
        "gse": gse,
        "label": label,
        "pathway_genes_detected": k_set,
        "bg_genes": n_bg,
        "n_permutations": n_perm,
        "seed": seed,
        "obs_mean_log2fc": obs_signed,
        "obs_mean_abs_log2fc": obs_abs,
        "obs_mean_t": obs_mean_t,
        "perm_null_mean_abs_log2fc": float(np.mean(perm_abs)),
        "perm_p_signed_two_sided": p_perm_signed_two,
        "perm_p_abs_one_sided": p_perm_abs_one,
        "perm_p_t_two_sided": p_perm_t_two,
        "assumption_note": "Competitive gene-sampling permutation across expressed background; assumes inter-gene independence.",
    }

    contrast_row = {
        "contrast_id": contrast_id,
        "gse": gse,
        "label": label,
        "n_case": len(case_cols),
        "n_ctrl": len(ctrl_cols),
        "paired_design": paired_design,
        "bg_genes": n_bg,
        "panel_detected": len(panel_pvals),
        "full_fdr_hit_genes_if_sparse": "|".join(genes[q_full_all < 0.05]) if (q_full_all < 0.05).sum() <= 1 else "",
        "n_sig_qfull_005": int(np.sum(q_full_all < 0.05)),
        "n_panel_qpanel_005": int(sum(1 for r in panel_rows if r["q_panel"] != "" and float(r["q_panel"]) < 0.05)),
        "gaa_log2fc": next((r["log2fc"] for r in panel_rows if r["gene"] == "GAA"), ""),
        "gaa_primary_p": next((r["primary_p"] for r in panel_rows if r["gene"] == "GAA"), ""),
        "gaa_q_panel": next((r["q_panel"] for r in panel_rows if r["gene"] == "GAA"), ""),
        "perm_obs_mean_log2fc": obs_signed,
        "perm_p_signed_two_sided": p_perm_signed_two,
        "perm_p_abs_one_sided": p_perm_abs_one,
    }
    return contrast_row, panel_rows, perm_row


def load_gpl570_map() -> tuple[dict[str, str], list[dict[str, Any]]]:
    """Parse GPL570.annot.gz probe-to-HGNC symbol map cleanly."""
    p = fetch("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", "geo/GPL570.annot.gz", timeout=120)
    probe_to_sym: dict[str, str] = {}
    in_table = False
    id_idx = sym_idx = -1
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(fh).rstrip("\n").split("\t")
                id_idx = header.index("ID")
                sym_idx = header.index("Gene symbol")
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_idx, sym_idx):
                continue
            pid = parts[id_idx].strip()
            raw_sym = parts[sym_idx].strip()
            if not raw_sym or raw_sym == "---":
                continue
            # Exclude ambiguous multi-gene probes containing '///'
            if "///" in raw_sym:
                continue
            # Map legacy GBA -> GBA1 for consistent HGNC symbol matching
            sym = "GBA1" if raw_sym == "GBA" else raw_sym
            probe_to_sym[pid] = sym
    return probe_to_sym, []


def age_months(label):
    match = re.fullmatch(r"(?:(\d+(?:\.\d+)?)y\s*)?(?:(\d+(?:\.\d+)?)m)?", label.strip())
    if not match or not any(match.groups()):
        raise ValueError(f"Unrecognized baseline age {label!r}")
    years, months = match.groups()
    return 12 * float(years or 0) + float(months or 0)


def biceps_age_sensitivity(expr, cases, controls, ages):
    samples = cases + controls
    age = np.array([ages[sample] for sample in samples])
    group = np.isin(samples, cases)
    design = np.column_stack([np.ones(len(samples)), group, age])
    values = expr[samples].to_numpy()
    keep = np.isfinite(values).all(axis=1) & (values.var(axis=1) > 0)
    y = values[keep].T
    beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    assert rank == design.shape[1]
    df = len(samples) - rank
    variance = ((y - design @ beta) ** 2).sum(axis=0) / df
    se = np.sqrt(variance * np.linalg.inv(design.T @ design)[1, 1])
    p = 2 * t_dist.sf(np.abs(beta[1] / se), df)
    q = false_discovery_control(p)
    base = {"gse": "GSE38680", "n_genes": len(q), "detail": "OLS expression ~ group + age_months; two-sided group coefficient, genome-wide BH"}
    rows = [dict(base, metric="age_adjusted_qfull_hits", value=int((q < 0.05).sum()),
                 median_case_age_months=np.median(age[group]), median_control_age_months=np.median(age[~group]), residual_df=df)]
    for i, gene in enumerate(expr.index[keep]):
        if gene in PANEL_GENES:
            rows.append(dict(base, metric="age_adjusted_group_log2fc", gene=gene, value=beta[1, i],
                             group_se=se[i], group_p=p[i], q_full=q[i]))
    return rows


def run_geo_cohorts() -> None:
    sample_rows: list[dict[str, Any]] = []
    contrast_rows: list[dict[str, Any]] = []
    all_panel_rows: list[dict[str, Any]] = []
    perm_rows: list[dict[str, Any]] = []
    probe_audit_rows: list[dict[str, Any]] = []
    sensitivity_notes: list[dict[str, Any]] = []

    # -----------------------------------------------------------------------
    # COHORT 1: GSE38680 (N=58 infantile-onset Pompe human skeletal muscle biopsies, GPL570)
    # -----------------------------------------------------------------------
    p38 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE38nnn/GSE38680/matrix/GSE38680_series_matrix.txt.gz",
        "geo/GSE38680_series_matrix.txt.gz",
        timeout=120,
    )
    meta38: dict[str, list[list[str]]] = {}
    data_start = 0
    with gzip.open(p38, "rt", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1")):
                parts = line.rstrip("\n").split("\t")
                meta38.setdefault(parts[0], []).append([x.strip('"') for x in parts[1:]])
            if line.startswith("!series_matrix_table_begin"):
                data_start = i + 1
                break

    gsms38 = meta38["!Sample_geo_accession"][0]
    titles38 = meta38["!Sample_title"][0]
    s38_info: list[dict[str, str]] = []
    for k, gsm in enumerate(gsms38):
        chars = {}
        for row in meta38["!Sample_characteristics_ch1"]:
            if ":" in row[k]:
                kk, vv = row[k].split(":", 1)
                chars[kk.strip().lower()] = vv.strip()
        rec = {
            "gse": "GSE38680",
            "gsm": gsm,
            "sample_title": titles38[k],
            "patient_id": chars.get("patient", ""),
            "tissue": chars.get("tissue", ""),
            "baseline_age_months": age_months(chars["age at baseline"]),
            "diagnosis": chars.get("diagnosis", ""),
            "treatment": chars.get("treatment", ""),
            "timepoint": chars.get("treatment time (rhgaa)", ""),
            "clinical_response": chars.get("response", ""),
            "included_in_primary": "yes",
            "audit_note": "MELAS non-Pompe disease control; sensitivity contrast excludes C.b.10.MELAS"
            if "MELAS" in chars.get("patient", "")
            else "Human infant skeletal muscle biopsy",
        }
        s38_info.append(rec)
        sample_rows.append(rec)

    df38_raw = pd.read_csv(p38, sep="\t", skiprows=data_start, comment="!", low_memory=False)
    df38_raw = df38_raw.rename(columns={df38_raw.columns[0]: "ID_REF"}).set_index("ID_REF")
    df38_raw = df38_raw.apply(pd.to_numeric, errors="coerce").dropna(how="any")

    probe_map, _ = load_gpl570_map()
    df38_raw["symbol"] = df38_raw.index.map(probe_map)
    df38_mapped = df38_raw.dropna(subset=["symbol"]).copy()
    num_cols38 = [c for c in df38_mapped.columns if c != "symbol"]
    df38_mapped["_mean"] = df38_mapped[num_cols38].mean(axis=1)

    # Audit probes for our 24-gene panel before deterministic max-mean collapse
    for sym in PANEL_GENES:
        sub = df38_mapped[df38_mapped["symbol"] == sym].sort_values("_mean", ascending=False)
        if len(sub) > 0:
            probe_audit_rows.append(
                {
                    "gse": "GSE38680",
                    "platform": "GPL570",
                    "gene": sym,
                    "n_unambiguous_probes": len(sub),
                    "selected_probe": str(sub.index[0]),
                    "selected_mean_log2": float(sub["_mean"].iloc[0]),
                    "all_probes": "|".join(map(str, sub.index.tolist())),
                }
            )
    df38_gene = (
        df38_mapped.sort_values("_mean", ascending=False)
        .drop_duplicates(subset=["symbol"], keep="first")
        .set_index("symbol")[num_cols38]
    )

    biceps_pompe = [r["gsm"] for r in s38_info if r["tissue"] == "Biceps muscle" and r["diagnosis"] == "Pompe"]
    biceps_ctrl = [r["gsm"] for r in s38_info if r["tissue"] == "Biceps muscle" and r["diagnosis"] == "Control"]
    biceps_ctrl_nomelas = [r["gsm"] for r in s38_info if r["tissue"] == "Biceps muscle" and r["diagnosis"] == "Control" and "MELAS" not in r["patient_id"]]
    sensitivity_notes.extend(biceps_age_sensitivity(df38_gene, biceps_pompe, biceps_ctrl,
                                                 {r["gsm"]: r["baseline_age_months"] for r in s38_info}))
    quad_ctrl = [r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["diagnosis"] == "Control"]
    quad_p0 = [r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["diagnosis"] == "Pompe" and r["timepoint"] == "00 Weeks"]
    quad_pos0 = [r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["timepoint"] == "00 Weeks" and "Positive" in r["clinical_response"]]
    quad_poor0 = [r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["timepoint"] == "00 Weeks" and "Poor" in r["clinical_response"]]

    # Paired 52w vs 0w across patients having both timepoints (P.q.1..P.q.10)
    p0_by_pat = {r["patient_id"]: r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["timepoint"] == "00 Weeks"}
    p52_by_pat = {r["patient_id"]: r["gsm"] for r in s38_info if r["tissue"] == "Quadriceps muscle" and r["timepoint"] == "52 Weeks"}
    paired_pats = sorted(set(p0_by_pat) & set(p52_by_pat))
    quad_pair_52 = [p52_by_pat[p] for p in paired_pats]
    quad_pair_0 = [p0_by_pat[p] for p in paired_pats]

    for cid, lbl, c_cols, k_cols, is_pair in [
        ("GSE38680_biceps_pompe_vs_ctrl", "GSE38680 Biceps IOPD vs Control (all)", biceps_pompe, biceps_ctrl, False),
        ("GSE38680_biceps_pompe_vs_ctrl_noMELAS", "GSE38680 Biceps IOPD vs Control (excl. MELAS)", biceps_pompe, biceps_ctrl_nomelas, False),
        ("GSE38680_quad_pompe0w_vs_ctrl", "GSE38680 Quadriceps IOPD baseline vs Control", quad_p0, quad_ctrl, False),
        ("GSE38680_quad_rhgaa52w_vs_0w_paired", "GSE38680 Quadriceps paired 52w rhGAA vs 0w", quad_pair_52, quad_pair_0, True),
        ("GSE38680_quad_responder_vs_poor_0w", "GSE38680 Quadriceps 0w Positive vs Poor ERT outcome", quad_pos0, quad_poor0, False),
    ]:
        cr, pr, perm = analyze_contrast(cid, "GSE38680", lbl, df38_gene, c_cols, k_cols, paired_design=is_pair)
        contrast_rows.append(cr)
        all_panel_rows.extend(pr)
        perm_rows.append(perm)

    # -----------------------------------------------------------------------
    # COHORT 2: GSE159062 (N=10, 3D tissue-engineered human Pompe skeletal muscle)
    # -----------------------------------------------------------------------
    p159_ph = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE159nnn/GSE159062/suppl/GSE159062_Pompe_vs_healthy-expression_matrix.csv.gz",
        "geo/GSE159062_Pompe_vs_healthy.csv.gz",
    )
    p159_tp = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE159nnn/GSE159062/suppl/GSE159062_rhGAA_vs_untreated-Pompe_expression_matrix.csv.gz",
        "geo/GSE159062_rhGAA_vs_untreated.csv.gz",
    )
    df159_ph = pd.read_csv(p159_ph)
    df159_ph["GeneName"] = df159_ph["GeneName"].replace({"GBA": "GBA1"})
    h_cols = ["healthy_s110", "healthy_s111F", "healthy_s115", "healthy_s116"]
    d_cols = ["disease_ip1", "disease_ip2", "disease_ip3"]
    df159_ph["_m"] = df159_ph[h_cols + d_cols].mean(axis=1)
    df159_ph_g = (
        df159_ph.dropna(subset=["GeneName"])
        .sort_values("_m", ascending=False)
        .drop_duplicates("GeneName", keep="first")
        .set_index("GeneName")[h_cols + d_cols]
    )
    df159_ph_log = np.log2(df159_ph_g.clip(lower=0.0) + 1.0)

    df159_tp = pd.read_csv(p159_tp)
    df159_tp["GeneName"] = df159_tp["GeneName"].replace({"GBA": "GBA1"})
    t_cols = ["treated_gaa.ip1", "treated_gaa.ip2", "treated_gaa.ip3"]
    df159_tp["_m"] = df159_tp[d_cols + t_cols].mean(axis=1)
    df159_tp_g = (
        df159_tp.dropna(subset=["GeneName"])
        .sort_values("_m", ascending=False)
        .drop_duplicates("GeneName", keep="first")
        .set_index("GeneName")[d_cols + t_cols]
    )
    df159_tp_log = np.log2(df159_tp_g.clip(lower=0.0) + 1.0)

    for gsm, title, pat, diag, trt in [
        ("GSM4818509", "Healthy-s110-1", "s110", "Healthy", "none"),
        ("GSM4818510", "Healthy-s111-2", "s111", "Healthy", "none"),
        ("GSM4818511", "Healthy-s115-3", "s115", "Healthy", "none"),
        ("GSM4818512", "Healthy-s116-4", "s116", "Healthy", "none"),
        ("GSM4818513", "Infantile Pompe-untreated - A", "IOPD_A", "Pompe", "none"),
        ("GSM4818514", "Infantile Pompe-untreated - B", "IOPD_B", "Pompe", "none"),
        ("GSM4818515", "Infantile Pompe-untreated - C", "IOPD_C", "Pompe", "none"),
        ("GSM4818516", "Infantile Pompe-rhGAA treated - A", "IOPD_A", "Pompe", "rhGAA 2ug/mL"),
        ("GSM4818517", "Infantile Pompe-rhGAA treated - B", "IOPD_B", "Pompe", "rhGAA 2ug/mL"),
        ("GSM4818518", "Infantile Pompe-rhGAA treated - C", "IOPD_C", "Pompe", "rhGAA 2ug/mL"),
    ]:
        sample_rows.append(
            {
                "gse": "GSE159062", "gsm": gsm, "sample_title": title, "patient_id": pat,
                "tissue": "3D engineered skeletal muscle", "diagnosis": diag, "treatment": trt,
                "timepoint": "2 weeks 3D", "clinical_response": "", "included_in_primary": "yes",
                "audit_note": "Deposited DESeq2-normalized counts log2(x+1) transformed; donors A/B/C paired for rhGAA contrast",
            }
        )

    cr, pr, perm = analyze_contrast(
        "GSE159062_muscle3d_pompe_vs_healthy", "GSE159062", "GSE159062 3D muscle IOPD vs Healthy",
        df159_ph_log, d_cols, h_cols, paired_design=False,
    )
    contrast_rows.append(cr); all_panel_rows.extend(pr); perm_rows.append(perm)

    cr, pr, perm = analyze_contrast(
        "GSE159062_muscle3d_rhgaa_vs_untreated_paired", "GSE159062", "GSE159062 3D muscle paired rhGAA vs untreated",
        df159_tp_log, t_cols, d_cols, paired_design=True,
    )
    contrast_rows.append(cr); all_panel_rows.extend(pr); perm_rows.append(perm)

    # -----------------------------------------------------------------------
    # COHORT 3: GSE155637 (N=6, c.-32-13T>G LOPD fibroblasts +/- deferoxamine; RAW integer counts + FPKM!)
    # -----------------------------------------------------------------------
    p155_rc = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155637/suppl/GSE155637_genes.readcount.annot.xlsx",
        "geo/GSE155637_readcount.xlsx",
    )
    p155_fp = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155637/suppl/GSE155637_genes.FPKM.annot.xlsx",
        "geo/GSE155637_FPKM.xlsx",
    )
    df155_rc = pd.read_excel(p155_rc)
    df155_fp = pd.read_excel(p155_fp)
    rc_ctrl = ["CTR01", "CTR02", "CTR03"]
    rc_dfx = ["DFX04", "DFX05", "DFX06"]
    raw_mat = df155_rc[rc_ctrl + rc_dfx].to_numpy(dtype=float)
    sf155, norm_mat = deseq2_median_of_ratios(raw_mat)
    print("GSE155637 DESeq2 median-of-ratios size factors:", dict(zip(rc_ctrl + rc_dfx, [fmt_dec(x, 4) for x in sf155])))

    df155_norm = pd.DataFrame(np.log2(norm_mat + 1.0), columns=rc_ctrl + rc_dfx)
    df155_norm["gene_name"] = df155_rc["gene_name"].replace({"GBA": "GBA1"})
    df155_norm["_m"] = df155_norm[rc_ctrl + rc_dfx].mean(axis=1)
    df155_norm_g = (
        df155_norm.dropna(subset=["gene_name"])
        .sort_values("_m", ascending=False)
        .drop_duplicates("gene_name", keep="first")
        .set_index("gene_name")[rc_ctrl + rc_dfx]
    )

    # Raw-vs-DESeq2 sensitivity Spearman rho on log2FC across expressed genes
    df155_rawlog = pd.DataFrame(np.log2(raw_mat + 1.0), columns=rc_ctrl + rc_dfx)
    df155_rawlog["gene_name"] = df155_rc["gene_name"].replace({"GBA": "GBA1"})
    df155_rawlog["_m"] = df155_norm["_m"]
    df155_rawlog_g = (
        df155_rawlog.dropna(subset=["gene_name"])
        .sort_values("_m", ascending=False)
        .drop_duplicates("gene_name", keep="first")
        .set_index("gene_name")[rc_ctrl + rc_dfx]
    )
    lfc_deseq = df155_norm_g[rc_dfx].mean(axis=1) - df155_norm_g[rc_ctrl].mean(axis=1)
    lfc_raw = df155_rawlog_g[rc_dfx].mean(axis=1) - df155_rawlog_g[rc_ctrl].mean(axis=1)
    expr_mask = (df155_norm_g.max(axis=1) > 0)
    rho_raw_deseq, _ = spearmanr(lfc_deseq[expr_mask], lfc_raw[expr_mask])

    fp_ctrl = ["CTR01Fib", "CTR02Fib", "CTR03Fib"]
    df155_fp["gene_name"] = df155_fp["gene_name"].replace({"GBA": "GBA1"})
    df155_fp["_m"] = df155_fp[fp_ctrl + rc_dfx].mean(axis=1)
    df155_fp_g = (
        df155_fp.dropna(subset=["gene_name"])
        .sort_values("_m", ascending=False)
        .drop_duplicates("gene_name", keep="first")
        .set_index("gene_name")[fp_ctrl + rc_dfx]
    )
    common_fp = df155_norm_g.index.intersection(df155_fp_g.index)
    lfc_fpkm = np.log2(df155_fp_g.loc[common_fp, rc_dfx] + 1.0).mean(axis=1) - np.log2(df155_fp_g.loc[common_fp, fp_ctrl] + 1.0).mean(axis=1)
    m_fp = (df155_norm_g.loc[common_fp].max(axis=1) > 0) & (df155_fp_g.loc[common_fp].max(axis=1) > 0)
    rho_fpkm_deseq, _ = spearmanr(lfc_deseq.loc[common_fp][m_fp], lfc_fpkm[m_fp])
    print(f"GSE155637 normalization sensitivity: Spearman rho (DESeq2 vs raw log2FC) = {fmt_dec(rho_raw_deseq, 4)}; (DESeq2 vs FPKM log2FC) = {fmt_dec(rho_fpkm_deseq, 4)}")
    sensitivity_notes.append(
        {
            "gse": "GSE155637",
            "metric": "DESeq2_vs_raw_log2FC_spearman_rho",
            "value": float(rho_raw_deseq),
            "n_genes": int(expr_mask.sum()),
            "detail": f"Exact upstream DESeq2 size factors {dict(zip(rc_ctrl + rc_dfx, [fmt_dec(x, 4) for x in sf155]))}",
        }
    )
    sensitivity_notes.append(
        {
            "gse": "GSE155637",
            "metric": "DESeq2_vs_FPKM_log2FC_spearman_rho",
            "value": float(rho_fpkm_deseq),
            "n_genes": int(m_fp.sum()),
            "detail": "Comparison against author-deposited FPKM log2(FPKM+1) fold changes",
        }
    )

    for gsm, title, trt in [
        ("GSM4709259", "CTR01Fib", "DMSO 0.1%"),
        ("GSM4709260", "CTR02Fib", "DMSO 0.1%"),
        ("GSM4709261", "CTR03Fib", "DMSO 0.1%"),
        ("GSM4709262", "DFX04", "Deferoxamine 10 uM"),
        ("GSM4709263", "DFX05", "Deferoxamine 10 uM"),
        ("GSM4709264", "DFX06", "Deferoxamine 10 uM"),
    ]:
        sample_rows.append(
            {
                "gse": "GSE155637", "gsm": gsm, "sample_title": title, "patient_id": "LOPD_c.-32-13T>G_line",
                "tissue": "Immortalized Pompe fibroblasts", "diagnosis": "Pompe (c.-32-13T>G)",
                "treatment": trt, "timepoint": "treatment", "clinical_response": "", "included_in_primary": "yes",
                "audit_note": "Raw integer counts normalized via exact DESeq2 median-of-ratios size factors; single cell line technical/biological replicates",
            }
        )

    cr, pr, perm = analyze_contrast(
        "GSE155637_fibro_dfx_vs_dmso", "GSE155637", "GSE155637 c.-32-13T>G fibroblasts Deferoxamine vs DMSO",
        df155_norm_g, rc_dfx, rc_ctrl, paired_design=False,
    )
    contrast_rows.append(cr); all_panel_rows.extend(pr); perm_rows.append(perm)

    # -----------------------------------------------------------------------
    # COHORT 4: GSE316968 (released 23 Mar 2026, N=5 GEO GSMs / 6 deposited CSV columns!)
    # -----------------------------------------------------------------------
    p316 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE316nnn/GSE316968/suppl/GSE316968_TMM_normalized_counts.csv.gz",
        "geo/GSE316968_TMM.csv.gz",
    )
    record_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=self&form=text&view=full"
    gsm = "GSM9463222"
    record = fetch(record_url.format(gsm), f"geo/{gsm}_record.txt").read_text()
    library = re.search(r"^!Sample_description = Library name: (.+)$", record, flags=re.M)
    if not library or library[1].strip() != "GAA_bsa_2":
        raise ValueError(f"{gsm} library annotation changed; reconcile controls before analysis")
    df316 = pd.read_csv(p316)
    df316["GeneID"] = df316["GeneID"].replace({"GBA": "GBA1"})
    # Forensic audit of duplicate BSA column GAA_bsa_1 vs GAA_bsa_2
    n_eq = int((df316["GAA_bsa_1"] == df316["GAA_bsa_2"]).sum())
    n_tot316 = len(df316)
    r_dup = float(df316["GAA_bsa_1"].corr(df316["GAA_bsa_2"]))
    max_abs_diff = float(np.nanmax(np.abs(df316["GAA_bsa_1"] - df316["GAA_bsa_2"])))
    print(f"GSE316968 forensic column audit: GAA_bsa_1 vs GAA_bsa_2 identical on {n_eq}/{n_tot316} rows, r={fmt_dec(r_dup, 6)}, max|diff|={fmt_dec(max_abs_diff, 8)}")
    sensitivity_notes.append(
        {
            "gse": "GSE316968",
            "metric": "duplicate_control_column_audit",
            "value": float(n_eq),
            "n_genes": n_tot316,
            "pearson_r": r_dup, "max_abs_difference": max_abs_diff,
            "detail": f"GAA_bsa_1 and GAA_bsa_2 are identical across {n_eq}/{n_tot316} rows (r={fmt_dec(r_dup, 6)}, max|diff|={fmt_dec(max_abs_diff, 8)}); GEO assigns GAA_bsa_2 to GSM9463222; GAA_bsa_3 has no independently confirmed GSM.",
        }
    )

    df316_g = df316.dropna(subset=["GeneID"]).drop_duplicates("GeneID", keep="first").set_index("GeneID")
    palm_cols = ["GAA_bsaPalm_1", "GAA_bsaPalm_2", "GAA_bsaPalm_3"]
    bsa_dedup_cols = ["GAA_bsa_1", "GAA_bsa_3"]
    bsa_naive_cols = ["GAA_bsa_1", "GAA_bsa_2", "GAA_bsa_3"]

    for gsm, title, trt, note in [
        ("GSM9463221", "GAA-CH, BSA, rep1", "BSA control", "GAA_bsa_1; near-identical to GAA_bsa_2"),
        ("GSM9463222", "GAA-CH, BSA, rep2", "BSA control", "GEO labels this GSM GAA_bsa_2; sensitivity analysis substitutes GAA_bsa_3, whose GSM identity remains open"),
        ("GSM9463223", "GAA-CH, BSA-Palmitate, rep1", "BSA-Palmitate 200 uM", "Single-patient Pompe skin fibroblast replicate"),
        ("GSM9463224", "GAA-CH, BSA-Palmitate, rep2", "BSA-Palmitate 200 uM", "Single-patient Pompe skin fibroblast replicate"),
        ("GSM9463225", "GAA-CH, BSA-Palmitate, rep3", "BSA-Palmitate 200 uM", "Single-patient Pompe skin fibroblast replicate"),
    ]:
        sample_rows.append(
            {
                "gse": "GSE316968", "gsm": gsm, "sample_title": title, "patient_id": "GAA-CH_fibroblast",
                "tissue": "Pompe skin fibroblasts", "diagnosis": "Pompe", "treatment": trt,
                "timepoint": "24h", "clinical_response": "", "included_in_primary": "sensitivity_only", "audit_note": note,
            }
        )

    cr, pr, perm = analyze_contrast(
        "GSE316968_fibro_palm_vs_bsa_dedup", "GSE316968", "GSE316968 palmitate vs BSA sensitivity (columns 1 and 3; sample reconciliation pending)",
        df316_g, palm_cols, bsa_dedup_cols, paired_design=False,
    )
    contrast_rows.append(cr); all_panel_rows.extend(pr); perm_rows.append(perm)

    cr_n, pr_n, perm_n = analyze_contrast(
        "GSE316968_fibro_palm_vs_bsa_naive6col", "GSE316968", "GSE316968 sensitivity: all six deposited columns",
        df316_g, palm_cols, bsa_naive_cols, paired_design=False,
    )
    contrast_rows.append(cr_n); all_panel_rows.extend(pr_n); perm_rows.append(perm_n)

    # -----------------------------------------------------------------------
    # AUDIT 5: GSE181180 (N=46 iPSC/ESC panel — formally audited & excluded for n=1 Pompe donor!)
    # -----------------------------------------------------------------------
    for gsm, title, pat, diag in [
        ("GSM5492110", "HPS0175_rep1", "HPS0175", "Pompe disease (iPSC)"),
        ("GSM5492111", "HPS0175_rep2", "HPS0175", "Pompe disease (iPSC)"),
        ("GSM5492126", "HPS0003_rep1", "HPS0003", "Healthy control (iPSC RIKEN 1A)"),
        ("GSM5492127", "HPS0003_rep2", "HPS0003", "Healthy control (iPSC RIKEN 1A)"),
        ("GSM5492128", "HPS0009_rep1", "HPS0009", "Healthy control (iPSC RIKEN 2A)"),
        ("GSM5492129", "HPS0009_rep2", "HPS0009", "Healthy control (iPSC RIKEN 2A)"),
        ("GSM5492130", "HES0001_rep1", "HES0001", "Healthy control (ESC KhES-1)"),
        ("GSM5492131", "HES0001_rep2", "HES0001", "Healthy control (ESC KhES-1)"),
        ("GSM5492132", "HES0003_rep1", "HES0003", "Healthy control (ESC KhES-3)"),
        ("GSM5492133", "HES0003_rep2", "HES0003", "Healthy control (ESC KhES-3)"),
    ]:
        sample_rows.append(
            {
                "gse": "GSE181180", "gsm": gsm, "sample_title": title, "patient_id": pat,
                "tissue": "Undifferentiated iPSC/ESC", "diagnosis": diag, "treatment": "untreated",
                "timepoint": "baseline", "clinical_response": "", "included_in_primary": "no_excluded_n1_donor",
                "audit_note": "Excluded from inferential DE after GSM metadata audit: only 1 Pompe donor (HPS0175 x2 technical replicates) out of 46 samples; avoids donor pseudo-replication.",
            }
        )

    # Build headline summary CSV across key contrasts and core Pompe genes
    headline_genes = ["GAA", "GYS1", "LAMP1", "LAMP2", "TFEB", "IGF2R", "SQSTM1", "CTSD", "CTSB", "GBA1", "ACE", "HSPA5"]
    headline_rows = [
        r for r in all_panel_rows
        if r["gene"] in headline_genes and r["contrast_id"] in {
            "GSE38680_biceps_pompe_vs_ctrl",
            "GSE38680_quad_pompe0w_vs_ctrl",
            "GSE38680_quad_rhgaa52w_vs_0w_paired",
            "GSE159062_muscle3d_pompe_vs_healthy",
            "GSE159062_muscle3d_rhgaa_vs_untreated_paired",
            "GSE155637_fibro_dfx_vs_dmso",
            "GSE316968_fibro_palm_vs_bsa_dedup",
        }
    ]

    write_csv(ROOT / "geo_gaa_samples.csv", sample_rows)
    write_csv(ROOT / "geo_gaa_contrasts.csv", contrast_rows)
    write_csv(ROOT / "geo_gaa_panel_results.csv", all_panel_rows)
    write_csv(ROOT / "geo_gaa_headline.csv", headline_rows)
    write_csv(ROOT / "geo_gaa_permutation_tests.csv", perm_rows)
    write_csv(ROOT / "geo_gaa_array_probe_audit.csv", probe_audit_rows)
    write_csv(ROOT / "geo_gaa_sensitivity_audit.csv", sensitivity_notes)

    print("\n=== GEO Contrast Summary ===")
    for cr in contrast_rows:
        g_lfc = fmt_dec(cr["gaa_log2fc"], 3) if cr["gaa_log2fc"] != "" else "NA"
        g_p = fmt_dec(cr["gaa_primary_p"], 5) if cr["gaa_primary_p"] != "" else "NA"
        print(
            f"  {cr['contrast_id']:44s} | n={cr['n_case']}v{cr['n_ctrl']} pair={str(cr['paired_design']):5s} "
            f"| bg={cr['bg_genes']:5d} | q_full<0.05={cr['n_sig_qfull_005']:4d} | q_pan<0.05={cr['n_panel_qpanel_005']:2d} "
            f"| GAA lfc={g_lfc} p={g_p} | perm_abs_p={fmt_dec(cr['perm_p_abs_one_sided'], 5)}"
        )


def main() -> None:
    run_open_targets()
    run_clinvar()
    run_geo_cohorts()


if __name__ == "__main__":
    main()
