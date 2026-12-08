"""Retrieve article-level bibliographic metadata from NCBI PubMed XML, backfill online dates via Crossref, and verify ClinicalTrials.gov v2 records for Pompe disease (GAA)."""

from __future__ import annotations

import csv
import json
import re
import xml.etree.ElementTree as ET
from primary import ROOT, eutil, fetch

IDS = [
    "40951993",  # C-branched iminosugars selective GAA chaperones (J Med Chem 2025; PDB 9GTW-9GTC)
    "43096012",  # Correction to C-branched iminosugars J Med Chem (Nov 2026)
    "43140144",  # Spatial transcriptomics of LOPD muscle (Acta Neuropathol Commun 2026)
    "43064808",  # French Pompe Registry anti-rhGAA antibodies in LOPD (J Neurol 2026)
    "43001311",  # Novel technology-driven ERT for Pompe disease (Mol Ther Adv 2026)
    "43054339",  # Pompe disease beyond GAA: modifiers, pathways, gene therapy (Front Med 2026)
    "41511518",  # First-line avalglucosidase alfa rapid myocardial hypertrophy regression IOPD (Pediatr Cardiol 2026)
    "42981762",  # Infusion-associated reactions during ERT in LOPD (Mol Genet Metab 2026)
    "42142433",  # Sensory neuronopathy secondary to AT845 gene therapy in Pompe (Neuromuscul Disord 2026)
    "41957585",  # GSE316968 primary paper: lysosomal membrane integrity & palmitate in Pompe (2026)
    "42442016",  # Neonatal AAV2/8-LSPhGAA gene therapy in Pompe cardiomyopathy (Mol Genet Metab 2026)
    "20393176",  # LOTS Phase 3 trial: alglucosidase alfa vs placebo in LOPD (NEJM 2010)
    "34800399",  # COMET Phase 3 trial: avalglucosidase alfa vs alglucosidase alfa in ERT-naive LOPD (Lancet Neurol 2021)
    "34800400",  # PROPEL Phase 3 trial: cipaglucosidase alfa + miglustat vs alglucosidase alfa + placebo (Lancet Neurol 2021)
    "40449831",  # Mini-COMET 97-week avalglucosidase alfa in IOPD (J Pediatr 2025)
    "36542086",  # Mini-COMET primary IOPD report (Genet Med 2023)
    "39439155",  # MZE001 first-in-human GYS1 inhibitor substrate reduction (Clin Pharmacol Ther 2024)
    "29061980",  # Roig-Zamboni et al. human lysosomal GAA structures 5NN3-5NN8 (Nat Commun 2017)
    "33953320",  # GSE159062 3D tissue-engineered human skeletal muscle Pompe model (2021)
    "33426149",  # GSE155637 deferoxamine splicing rescue of c.-32-13T>G (2021)
    "22658377",  # GSE38680 infantile-onset Pompe biceps and longitudinal quadriceps ERT biopsies (2012)
    "39523364",  # Immune cell infiltrates in IOPD skeletal muscle (Sci Rep 2024)
]

NCTS = [
    "NCT00158600",  # LOTS Phase 3 alglucosidase alfa vs placebo (LOPD)
    "NCT02782741",  # COMET Phase 3 avalglucosidase alfa vs alglucosidase alfa (ERT-naive LOPD)
    "NCT03729362",  # PROPEL Phase 3 cipaglucosidase alfa + miglustat vs alglucosidase alfa + placebo (LOPD)
    "NCT04138277",  # PROPEL open-label extension (ATB200-07)
    "NCT03019406",  # Mini-COMET Phase 2 avalglucosidase alfa (IOPD)
    "NCT05249621",  # MZE001 Phase 1 GYS1 inhibitor
    "NCT04174105",  # FORTIS Phase 1/2 AT845 (zocaglusagene nuzaparvovec) AAV8 gene therapy
    "NCT04093349",  # RESOLUTE Phase 1/2 SPK-3006 liver-directed AAV gene therapy
    "NCT03533673",  # ACTUS-101 Phase 1 AAV2/8-LSPhGAA liver-directed gene therapy
]

MONTH_NUM = {
    "Jan": "01", "Feb": "02", "Mar": "03", "Apr": "04", "May": "05", "Jun": "06",
    "Jul": "07", "Aug": "08", "Sep": "09", "Oct": "10", "Nov": "11", "Dec": "12",
}
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}")


def _fmt_parts(parts) -> str:
    if not parts or len(parts) < 3:
        return ""
    return f"{int(parts[0]):04d}-{int(parts[1]):02d}-{int(parts[2]):02d}"


def _crossref_online(pmid: str, doi: str) -> str:
    if not doi:
        return ""
    try:
        payload = json.loads(
            fetch(f"https://api.crossref.org/works/{doi}", f"crossref/{pmid}.json").read_text(encoding="utf-8")
        )
    except Exception:
        return ""
    msg = payload.get("message", {})
    po = (msg.get("published-online") or {}).get("date-parts") or [[]]
    return _fmt_parts(po[0])


def _entrez_date(article) -> str:
    for node in article.findall("./PubmedData/History/PubMedPubDate"):
        if node.attrib.get("PubStatus") == "entrez":
            y, m, d = node.findtext("Year"), node.findtext("Month"), node.findtext("Day")
            if y and m and d:
                return f"{int(y):04d}-{int(m):02d}-{int(d):02d}"
    return ""


def _pubdate_iso(date_el) -> str:
    if date_el is None:
        return ""
    y = date_el.findtext("Year")
    m = MONTH_NUM.get(date_el.findtext("Month") or "", "")
    d = date_el.findtext("Day")
    if y and m and d:
        return f"{int(y):04d}-{m}-{int(d):02d}"
    return ""


def main() -> None:
    path = eutil("efetch", "pubmed/referenced.xml", db="pubmed", id=",".join(IDS), retmode="xml")
    rows: dict[str, dict] = {}
    abstracts_dump: dict[str, dict] = {}
    for article in ET.parse(path).findall("PubmedArticle"):
        citation = article.find("./MedlineCitation")
        art = citation.find("Article")
        pmid = citation.findtext("PMID") or ""
        date = art.find("Journal/JournalIssue/PubDate")
        online = art.find("ArticleDate")
        status = article.findtext("./PubmedData/PublicationStatus") or ""
        doi = article.findtext("./PubmedData/ArticleIdList/ArticleId[@IdType='doi']") or ""
        authors = art.findall("AuthorList/Author")
        first_name = ""
        last_name = ""
        if authors:
            first_au = authors[0]
            first_name = ((first_au.findtext("LastName") or "") + " " + (first_au.findtext("Initials") or "")).strip()
            last_au = authors[-1]
            last_name = ((last_au.findtext("LastName") or "") + " " + (last_au.findtext("Initials") or "")).strip()

        emails = []
        for aff in art.findall(".//Affiliation"):
            if aff.text:
                for em in EMAIL_RE.findall(aff.text):
                    em_clean = em.rstrip(".")
                    if em_clean not in emails:
                        emails.append(em_clean)

        pm_article_date = "-".join(x.text or "" for x in online) if online is not None else ""
        entrez_dt = _entrez_date(article)
        online_date = pm_article_date
        online_source = "PubMed ArticleDate" if pm_article_date else ""
        if not online_date or (entrez_dt and entrez_dt < online_date):
            cr_dt = _crossref_online(pmid, doi)
            if cr_dt and (not online_date or cr_dt < online_date):
                online_date = cr_dt
                online_source = (
                    f"Crossref published-online (PubMed ArticleDate {pm_article_date})"
                    if pm_article_date
                    else "Crossref published-online"
                )
        if not online_date:
            online_date = _pubdate_iso(date) or entrez_dt
            online_source = "PubMed PubDate/Entrez"

        ji = art.find("Journal/JournalIssue")
        vol = ji.findtext("Volume") or "" if ji is not None else ""
        iss = ji.findtext("Issue") or "" if ji is not None else ""
        pg = art.findtext("Pagination/MedlinePgn") or art.findtext("ELocationID[@EIdType='pii']") or ""
        title_txt = "".join(art.find("ArticleTitle").itertext()).strip()
        abs_parts = []
        for ab in art.findall("Abstract/AbstractText"):
            lbl = ab.attrib.get("Label")
            txt = "".join(ab.itertext()).strip()
            abs_parts.append(f"{lbl}: {txt}" if lbl else txt)
        rows[pmid] = {
            "pmid": pmid,
            "doi": doi,
            "first_author": first_name,
            "senior_author": last_name,
            "title": title_txt,
            "journal": art.findtext("Journal/ISOAbbreviation") or art.findtext("Journal/Title") or "",
            "volume": vol,
            "issue": iss,
            "pages": pg,
            "issue_date": " ".join(x.text or "" for x in date) if date is not None else "",
            "online_date": online_date,
            "online_date_source": online_source,
            "pubmed_status": status,
        }
        abstracts_dump[pmid] = {
            "title": title_txt,
            "first_author": first_name,
            "senior_author": last_name,
            "emails": emails,
            "abstract": "\n".join(abs_parts),
        }

    missing = [i for i in IDS if i not in rows]
    if missing:
        raise ValueError(f"PubMed did not return {missing}")

    with (ROOT / "gaa_primary_literature.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[IDS[0]]))
        writer.writeheader()
        writer.writerows(rows[i] for i in IDS)

    (ROOT / ".cache" / "pubmed" / "abstracts_verified.json").write_text(
        json.dumps(abstracts_dump, indent=2), encoding="utf-8"
    )

    trial_rows = []
    for nct in NCTS:
        payload = json.loads(
            fetch(f"https://clinicaltrials.gov/api/v2/studies/{nct}", f"ctgov/{nct}.json").read_text(encoding="utf-8")
        )
        ps = payload.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        if idm.get("nctId") != nct:
            raise ValueError(f"CT.gov mismatch for {nct}")
        stm = ps.get("statusModule", {})
        des = ps.get("designModule", {})
        spon = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
        ivs = [i.get("name", "") for i in ps.get("armsInterventionsModule", {}).get("interventions", [])]
        endpoints = ps.get("outcomesModule", {}).get("primaryOutcomes", [])
        results = payload.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
        analyses = [{"measure": outcome["title"], **analysis} for outcome in results
                    if outcome.get("type") == "PRIMARY" for analysis in outcome.get("analyses", [])]
        trial_rows.append(
            {
                "nct_id": nct,
                "acronym": idm.get("acronym") or "",
                "brief_title": idm.get("briefTitle") or "",
                "status": stm.get("overallStatus") or "",
                "phases": "|".join(des.get("phases") or []),
                "enrollment": des.get("enrollmentInfo", {}).get("count") or "",
                "enrollment_type": des.get("enrollmentInfo", {}).get("type") or "",
                "start_date": (stm.get("startDateStruct") or {}).get("date") or "",
                "primary_completion_date": (stm.get("primaryCompletionDateStruct") or {}).get("date") or "",
                "primary_endpoints": " | ".join(f"{o['measure']} ({o.get('timeFrame', '')})" for o in endpoints),
                "registered_primary_analyses": json.dumps(analyses, ensure_ascii=False),
                "has_results": str(bool(payload.get("hasResults", False))),
                "lead_sponsor": spon.get("name") or "",
                "interventions": "; ".join(ivs),
            }
        )

    with (ROOT / "gaa_clinical_trials.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(trial_rows[0]))
        writer.writeheader()
        writer.writerows(trial_rows)

    print(f"Verified {len(IDS)} PubMed records -> gaa_primary_literature.csv and {len(trial_rows)} CT.gov records -> gaa_clinical_trials.csv")
    for i in IDS:
        r = rows[i]
        ems = ", ".join(abstracts_dump[i]["emails"][:2])
        print(f"  {r['pmid']} | {r['doi']:34s} | {r['first_author']:18s} | {r['journal']} | {r['online_date']} | emails=[{ems}]")


if __name__ == "__main__":
    main()
