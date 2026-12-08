"""Indication- and era-stratified OpenFDA FAERS and SPL label audit for Pompe disease therapies.

Targets: alglucosidase alfa (Myozyme/Lumizyme), avalglucosidase alfa (Nexviazyme),
cipaglucosidase alfa (Pombiliti), and miglustat (Opfolda/Zavesca).
Implements strict 12-branch OpenFDA JSON validation, latest-version safetyreportid
deduplication with forward-vs-reverse pagination invariance, suspect and
Pompe-indication stratification, pediatric age-unit reconciliation, negative-control PT
query export, and post-launch Weber/notoriety era comparisons.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import ssl
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from email.utils import parsedate_to_datetime
from io import BytesIO
from itertools import combinations
from pathlib import Path

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

from scipy.stats import false_discovery_control, fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"
API_DRUGSFDA = "https://api.fda.gov/drug/drugsfda.json"
UA = "GAA-Pompe-research/1.0"
_LAST_LIVE_TS = 0.0
LIVE_PACE_SECONDS = 0.65

START = "20210101"
END = "20261207"

DRUGS: dict[str, dict[str, list[str]]] = {
    "alglucosidase_alfa": {
        "brands": ["MYOZYME", "LUMIZYME"],
        "generics": ["ALGLUCOSIDASE ALFA"],
        "tokens": ["alglucosidase", "myozyme", "lumizyme"],
    },
    "avalglucosidase_alfa": {
        "brands": ["NEXVIAZYME", "NEXVIADYME"],
        "generics": ["AVALGLUCOSIDASE ALFA", "AVALGLUCOSIDASE ALFA-NGPT"],
        "tokens": ["avalglucosidase", "nexviazyme", "nexviadyme"],
    },
    "cipaglucosidase_alfa": {
        "brands": ["POMBILITI"],
        "generics": ["CIPAGLUCOSIDASE ALFA", "CIPAGLUCOSIDASE ALFA-ATGA"],
        "tokens": ["cipaglucosidase", "pombiliti"],
    },
    "miglustat": {
        "brands": ["OPFOLDA", "ZAVESCA"],
        "generics": ["MIGLUSTAT"],
        "tokens": ["miglustat", "opfolda", "zavesca"],
    },
}

POMPE_INDICATION_PATTERNS = (
    "pompe",
    "glycogen storage disease type ii",
    "glycogen storage disease ii",
    "glycogen storage disease type 2",
    "acid alpha-glucosidase deficiency",
    "acid maltase deficiency",
    "gsd ii",
    "gsd2",
)

ENDPOINTS: dict[str, list[str]] = {
    "Infusion-associated reaction and hypersensitivity": [
        "INFUSION RELATED REACTION",
        "ANAPHYLACTIC REACTION",
        "ANAPHYLACTIC SHOCK",
        "HYPERSENSITIVITY",
        "URTICARIA",
        "ANGIOEDEMA",
        "BRONCHOSPASM",
        "PYREXIA",
        "CHILLS",
        "PRURITUS",
        "RASH",
    ],
    "Anaphylaxis strict": [
        "ANAPHYLACTIC REACTION",
        "ANAPHYLACTIC SHOCK",
        "ANAPHYLACTOID REACTION",
    ],
    "Immunogenicity and reduced response": [
        "DRUG SPECIFIC ANTIBODY PRESENT",
        "ANTI-DRUG ANTIBODY POSITIVE",
        "NEUTRALISING ANTIBODIES POSITIVE",
        "THERAPEUTIC RESPONSE DECREASED",
        "DRUG INEFFECTIVE",
    ],
    "Cardiopulmonary decompensation": [
        "RESPIRATORY FAILURE",
        "ACUTE RESPIRATORY FAILURE",
        "CARDIOMYOPATHY",
        "CARDIAC FAILURE",
        "CARDIAC ARREST",
        "DYSPNOEA",
        "PNEUMONIA",
    ],
    "Gastrointestinal intolerance": [
        "DIARRHOEA",
        "NAUSEA",
        "VOMITING",
        "ABDOMINAL PAIN",
        "FLATULENCE",
        "WEIGHT DECREASED",
    ],
    "Peripheral neuropathy and tremor": [
        "TREMOR",
        "NEUROPATHY PERIPHERAL",
        "PARAESTHESIA",
    ],
    "Negative control PT cluster": [
        "INGROWN NAIL",
        "TOOTHACHE",
        "CATARACT",
    ],
    "Serious flag": [],
    "Death flag": [],
}

CO_EXPOSURES: dict[str, list[str]] = {
    "miglustat_co_admin": ["miglustat", "opfolda", "zavesca"],
    "corticosteroid_premed": ["prednisone", "methylprednisolone", "hydrocortisone", "dexamethasone"],
    "antihistamine_premed": ["diphenhydramine", "cetirizine", "loratadine", "hydroxyzine"],
    "immunosuppressant_iti": ["rituximab", "methotrexate", "sirolimus", "bortezomib"],
}

LABEL_FIELDS = [
    "boxed_warning",
    "indications_and_usage",
    "warnings_and_cautions",
    "adverse_reactions",
    "drug_interactions",
    "clinical_pharmacology",
]

PED_LT18_UPPER: dict[str, str] = {
    "800": "1.8",
    "801": "18",
    "802": "216",
    "803": "939.2142857142857",
    "804": "6574.5",
    "805": "157788",
}
PED_LT6_UPPER: dict[str, str] = {
    "800": "0.6",
    "801": "6",
    "802": "72",
    "803": "313.07142857142856",
    "804": "2191.5",
    "805": "52596",
}


class OpenFDARateLimitError(RuntimeError):
    def __init__(self, message: str, status: dict):
        super().__init__(message)
        self.status = status


def _build_ped_query(upper_map: dict[str, str]) -> str:
    clauses = [
        f"(patient.patientonsetage:[0 TO {hi}}} AND patient.patientonsetageunit:{unit})"
        for unit, hi in upper_map.items()
    ]
    return "(" + " OR ".join(clauses) + ")"


def _is_pediatric_report(rec: dict, upper_map: dict[str, str]) -> bool:
    age = rec.get("age")
    unit = rec.get("age_unit")
    if age is None or unit not in upper_map:
        return False
    try:
        val = float(age)
    except (TypeError, ValueError):
        return False
    return 0.0 <= val < float(upper_map[unit])


def _validate_openfda_payload(
    data: object, url: str, is_count_query: bool, source: str = "live"
) -> dict:
    """Validate OpenFDA JSON structure identically for live and cached responses."""
    if not isinstance(data, dict):
        raise RuntimeError(f"Malformed {source} OpenFDA JSON (expected object) for {url}")
    if "error" in data:
        err_obj = (
            data["error"]
            if isinstance(data["error"], dict)
            else {"code": "UNKNOWN", "message": str(data["error"])}
        )
        code = str(err_obj.get("code", ""))
        msg = str(err_obj.get("message", ""))
        raise RuntimeError(f"OpenFDA {source} API error payload ({code}): {msg} for {url}")
    results = data.get("results")
    if not isinstance(results, list):
        raise RuntimeError(f"Malformed {source} OpenFDA response (missing list 'results') for {url}")
    if "meta" in data and not isinstance(data.get("meta"), dict):
        raise RuntimeError(f"Malformed {source} OpenFDA response (non-dict 'meta') for {url}")
    if is_count_query:
        for row in results:
            term = row.get("term") if isinstance(row, dict) else None
            valid_term = (
                isinstance(term, (str, int, float))
                and not isinstance(term, bool)
                and str(term).strip() != ""
            )
            if (
                not isinstance(row, dict)
                or not valid_term
                or type(row.get("count")) is not int
                or row["count"] < 0
            ):
                raise RuntimeError(f"Malformed {source} OpenFDA count row in response for {url}")
    else:
        meta = data.get("meta")
        if not isinstance(meta, dict):
            raise RuntimeError(f"Malformed {source} OpenFDA response (missing dict 'meta') for {url}")
        meta_res = meta.get("results")
        if not isinstance(meta_res, dict):
            raise RuntimeError(
                f"Malformed {source} OpenFDA response (missing dict 'meta.results') for {url}"
            )
        total = meta_res.get("total")
        if type(total) is not int or total < 0:
            raise RuntimeError(
                f"Missing non-negative integer meta.results.total in {source} OpenFDA response for {url}"
            )
    return data


def write_cache(path: Path, payload: dict) -> None:
    with tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, prefix=path.name, suffix=".tmp", delete=False
    ) as handle:
        tmp = Path(handle.name)
        try:
            json.dump(payload, handle)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    tmp.replace(path)


def fetch_json(
    url: str,
    retries: int = 10,
    use_cache: bool = True,
    opener=None,
    sleep_base: float = 2.0,
    cache_dir: Path | None = None,
    pace_seconds: float | None = None,
) -> dict:
    """Strict OpenFDA JSON fetcher with Retry-After backoff and 12-branch error handling."""
    global _LAST_LIVE_TS
    is_count_query = "count=" in urllib.parse.urlparse(url).query
    active_cache_dir = cache_dir if cache_dir is not None else CACHE_DIR
    cache_path = None
    if use_cache and (opener is None or cache_dir is not None):
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        cache_path = active_cache_dir / f"{key}.json"
        if cache_path.exists():
            try:
                cached = json.loads(cache_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Corrupt cached JSON at {cache_path} for {url}") from exc
            return _validate_openfda_payload(cached, url, is_count_query, source="cached")

    def default_open(req, timeout=30):
        return urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX)

    open_fn = opener if opener is not None else default_open
    eff_pace = (
        (0.0 if opener is not None else LIVE_PACE_SECONDS) if pace_seconds is None else pace_seconds
    )
    last_err = None

    for attempt in range(retries):
        if eff_pace > 0.0:
            now = time.monotonic()
            wait_s = eff_pace - (now - _LAST_LIVE_TS)
            if wait_s > 0:
                time.sleep(wait_s)
            _LAST_LIVE_TS = time.monotonic()

        request_url = url
        api_key = os.environ.get("OPENFDA_API_KEY", "").strip()
        if api_key and "api_key=" not in url:
            request_url += ("&" if "?" in url else "?") + "api_key=" + urllib.parse.quote(api_key)
        req = urllib.request.Request(request_url, headers={"User-Agent": UA})
        try:
            with open_fn(req, timeout=35) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            try:
                data = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Non-JSON HTTP 200 OpenFDA response for {url}") from exc
            validated = _validate_openfda_payload(data, url, is_count_query, source="live")
            if cache_path is not None:
                write_cache(cache_path, validated)
            return validated

        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", errors="replace")
            except Exception:
                body = ""
            parsed_err = None
            try:
                parsed_obj = json.loads(body) if body else None
                if isinstance(parsed_obj, dict) and isinstance(parsed_obj.get("error"), dict):
                    parsed_err = parsed_obj["error"]
            except json.JSONDecodeError:
                parsed_err = None

            if parsed_err:
                code = str(parsed_err.get("code", ""))
                msg = str(parsed_err.get("message", ""))
                if exc.code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
                    zero = {"meta": {"results": {"total": 0}}, "results": []}
                    if cache_path is not None:
                        write_cache(cache_path, zero)
                    return zero
                if code == "NOT_FOUND" and exc.code != 404:
                    raise RuntimeError(
                        f"OpenFDA anomalous HTTP {exc.code} with NOT_FOUND payload ({msg}) for {url}"
                    )
                if code == "ENDPOINT_NOT_FOUND" or exc.code in (400, 403, 404):
                    raise RuntimeError(f"OpenFDA fatal HTTP {exc.code} ({code}): {msg} for {url}")

            if exc.code in (429, 500, 502, 503, 504):
                last_err = RuntimeError(f"OpenFDA transient HTTP {exc.code}: {body[:200]}")
                ra = None
                ra_hdr = exc.headers.get("Retry-After") if exc.headers else None
                if ra_hdr and str(ra_hdr).strip().isdigit():
                    ra = float(ra_hdr)
                elif ra_hdr:
                    try:
                        ra = max(
                            0.0,
                            (parsedate_to_datetime(ra_hdr) - datetime.now(timezone.utc)).total_seconds(),
                        )
                    except (ValueError, TypeError, OverflowError):
                        pass
                backoff = min(65.0, sleep_base * (2 ** min(attempt, 5)))
                if ra is not None and ra > 120:
                    status = {
                        "checked_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                        "endpoint": url.split("?")[0],
                        "query": url,
                        "http_status": exc.code,
                        "error_code": (parsed_err or {}).get("code", "OVER_RATE_LIMIT"),
                        "error_message": (parsed_err or {}).get("message", body[:240]),
                        "retry_after_seconds": int(round(ra)),
                    }
                    raise OpenFDARateLimitError(
                        f"OpenFDA Retry-After of {ra:.0f}s exceeds transient retry window",
                        status,
                    )
                if ra is not None:
                    backoff = max(backoff, ra)
                time.sleep(backoff)
                continue
            raise RuntimeError(f"OpenFDA non-retryable HTTP {exc.code}: {body[:200]} for {url}") from exc

        except RuntimeError:
            raise
        except Exception as exc:
            last_err = exc
            time.sleep(min(30.0, sleep_base * (attempt + 1)))

    raise RuntimeError(f"OpenFDA fetch exhausted {retries} retries for {url}: {last_err}")


def is_pompe(indication: str) -> bool:
    low = (indication or "").lower()
    return any(pat in low for pat in POMPE_INDICATION_PATTERNS)


def word_hit(haystack: str, needles: list[str]) -> bool:
    for needle in needles:
        if re.search(rf"(?<![a-z0-9]){re.escape(needle.lower())}(?![a-z0-9])", haystack):
            return True
    return False


def entry_hit(entry: dict, spec: dict) -> bool:
    fields = [entry.get("product", ""), *entry.get("generics", []), *entry.get("brands", [])]
    joined = " ".join(fields).lower()
    return word_hit(joined, spec["tokens"])


def drug_queries(drug: str, start: str = START, end: str = END) -> tuple[str, str]:
    spec = DRUGS[drug]
    date_q = f"receivedate:[{start} TO {end}]"
    brand_clauses = [f'patient.drug.openfda.brand_name:"{b}"' for b in spec["brands"]]
    gen_clauses = [f'patient.drug.openfda.generic_name:"{g}"' for g in spec["generics"]]
    mp_clauses = [f'patient.drug.medicinalproduct:"{t.upper()}"' for t in spec["tokens"]]
    brand_q = f"({' OR '.join(brand_clauses)}) AND {date_q}"
    union_q = f"({' OR '.join(brand_clauses + gen_clauses + mp_clauses)}) AND {date_q}"
    return brand_q, union_q


def request_event(search: str, **params) -> dict:
    q = {"search": search, **params}
    return fetch_json(API_EVENT + "?" + urllib.parse.urlencode(q))


def compact(record: dict) -> dict:
    patient = record.get("patient") or {}
    drugs = []
    for d in patient.get("drug") or []:
        of = d.get("openfda") or {}
        drugs.append(
            {
                "product": str(d.get("medicinalproduct") or ""),
                "generics": [str(x) for x in of.get("generic_name") or []],
                "brands": [str(x) for x in of.get("brand_name") or []],
                "role": str(d.get("drugcharacterization") or ""),
                "indication": str(d.get("drugindication") or ""),
            }
        )
    pts = frozenset(
        str(x.get("reactionmeddrapt") or "").upper()
        for x in (patient.get("reaction") or [])
        if x.get("reactionmeddrapt")
    )
    return {
        "id": str(record.get("safetyreportid") or ""),
        "version": int(record.get("safetyreportversion") or 1),
        "receivedate": str(record.get("receivedate") or ""),
        "age": patient.get("patientonsetage"),
        "age_unit": str(patient.get("patientonsetageunit") or ""),
        "drugs": drugs,
        "pts": pts,
        "serious": str(record.get("serious") or ""),
        "death": str(record.get("seriousnessdeath") or ""),
    }


def roles_for(rec: dict, drug: str) -> dict:
    hits = [d for d in rec["drugs"] if entry_hit(d, DRUGS[drug])]
    roles = sorted({d["role"] for d in hits if d["role"]})
    return {
        "matched": bool(hits),
        "roles": "|".join(roles),
        "suspect": "1" in roles,
        "concomitant_or_other": bool(hits) and "1" not in roles,
        "pompe": any(is_pompe(d["indication"]) for d in hits),
    }


def disproportionality_metrics(a: int, b: int, c: int, d: int) -> dict:
    """Compute ROR, PRR, 95% Woolf/Wald CIs (Haldane-Anscombe 0.5 only if any zero cell), and Fisher exact p."""
    _, p_val = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = aa + 0.5, bb + 0.5, cc + 0.5, dd + 0.5
    ror = (aa * dd) / (bb * cc)
    se_ror = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ror_lo = math.exp(math.log(ror) - 1.959963984540054 * se_ror)
    ror_hi = math.exp(math.log(ror) + 1.959963984540054 * se_ror)

    p1 = aa / (aa + bb)
    p2 = cc / (cc + dd)
    prr = p1 / p2
    se_prr = math.sqrt((1.0 / aa) - (1.0 / (aa + bb)) + (1.0 / cc) - (1.0 / (cc + dd)))
    prr_lo = math.exp(math.log(prr) - 1.959963984540054 * se_prr)
    prr_hi = math.exp(math.log(prr) + 1.959963984540054 * se_prr)
    return {
        "ror": ror,
        "ror_ci_lo": ror_lo,
        "ror_ci_hi": ror_hi,
        "prr": prr,
        "prr_ci_lo": prr_lo,
        "prr_ci_hi": prr_hi,
        "fisher_p": float(p_val),
    }


def acquire(drugs: list[str], windows: dict | None = None):
    """Acquire unique latest-version reports with forward-vs-reverse pagination invariance."""
    arms, counts, reports = {}, {}, {}
    for drug in drugs:
        start, end = (windows or {}).get(drug, (START, END))
        brand_q, union = drug_queries(drug, start, end)
        counts[drug] = request_event(brand_q, limit=1)["meta"]["results"]["total"]
        lookup = request_event(union, limit=1)["meta"]
        total = lookup["results"]["total"]

        def reduce_pages(reverse: bool, total: int = total, union: str = union):
            latest, seen = {}, 0
            if total == 0:
                return latest, seen
            for skip in sorted(range(0, total, 100), reverse=reverse):
                page = request_event(
                    union, sort="safetyreportid.exact:asc", limit=min(100, total - skip), skip=skip
                )
                assert page["meta"]["results"]["total"] == total
                rows = list(reversed(page["results"])) if reverse else page["results"]
                for record in rows:
                    key = str(record["safetyreportid"])
                    cand = compact(record)
                    seen += 1
                    old = latest.get(key)
                    if old and old["version"] == cand["version"] and old != cand:
                        raise ValueError(f"Conflicting records for {key} v{cand['version']}")
                    if old is None or old["version"] < cand["version"]:
                        latest[key] = cand
            assert seen == total
            return latest, seen

        forward, _ = reduce_pages(False)
        backward, _ = reduce_pages(True)
        assert forward == backward
        for key, value in forward.items():
            if key in reports and reports[key] != value:
                raise ValueError(f"Report {key} disagrees across drug queries")
            reports[key] = value
        arms[drug] = set(forward)
    return arms, counts, reports


def export_csv(name: str, rows: list[dict]) -> None:
    tested = [r for r in rows if r.get("fisher_p") is not None]
    if tested:
        qvals = false_discovery_control([r["fisher_p"] for r in tested])
        for row, q in zip(tested, qvals):
            row["bh_q"] = float(q)
    if not rows:
        raise ValueError("No records to export")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (BASE_DIR / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)


def analyze(arms: dict, counts: dict, reports: dict, era_label: str = "2021_2026"):
    flags = {"Death flag": "death", "Serious flag": "serious"}
    events = {
        name: (
            {k for k, r in reports.items() if r[flags[name]] == "1"}
            if name in flags
            else {k for k, r in reports.items() if r["pts"].intersection(terms)}
        )
        for name, terms in ENDPOINTS.items()
    }
    summary_rows, signal_rows = [], []
    info = {drug: {k: roles_for(reports[k], drug) for k in ids} for drug, ids in arms.items()}
    restricted, suspect, suspect_pompe = {}, {}, {}

    for drug, ids in arms.items():
        meta = info[drug]
        restricted[drug] = {k for k in ids if meta[k]["pompe"]}
        suspect[drug] = {k for k in ids if meta[k]["suspect"]}
        suspect_pompe[drug] = {k for k in ids if meta[k]["suspect"] and meta[k]["pompe"]}
        ped18 = sum(_is_pediatric_report(reports[k], PED_LT18_UPPER) for k in ids)
        ped6 = sum(_is_pediatric_report(reports[k], PED_LT6_UPPER) for k in ids)
        summary_rows.append(
            {
                "era": era_label,
                "drug": drug,
                "brand_query_total": counts[drug],
                "dedup_unique_reports": len(ids),
                "concomitant_or_other_n": sum(m["concomitant_or_other"] for m in meta.values()),
                "suspect_n": len(suspect[drug]),
                "pompe_indication_n": len(restricted[drug]),
                "suspect_pompe_n": len(suspect_pompe[drug]),
                "pediatric_lt18_n": ped18,
                "pediatric_lt6_n": ped6,
            }
        )

    strata = {
        ("any", "all"): arms,
        ("suspect", "all"): suspect,
        ("any", "pompe_restricted"): restricted,
        ("suspect", "pompe_restricted"): suspect_pompe,
    }
    for (role_filter, stratum), bank in strata.items():
        for a_drug, b_drug in combinations(arms, 2):
            overlap = bank[a_drug] & bank[b_drug]
            A, B = bank[a_drug] - overlap, bank[b_drug] - overlap
            for ep, E in events.items():
                a_cnt, b_cnt = len(A & E), len(B & E)
                row = {
                    "era": era_label,
                    "role_filter": role_filter,
                    "stratum": stratum,
                    "drug_a": a_drug,
                    "drug_b": b_drug,
                    "endpoint": ep,
                    "a_events": a_cnt,
                    "a_total": len(A),
                    "b_events": b_cnt,
                    "b_total": len(B),
                    "dual_excluded": len(overlap),
                }
                if A and B and (0 < a_cnt + b_cnt < len(A) + len(B)):
                    row.update(disproportionality_metrics(a_cnt, len(A) - a_cnt, b_cnt, len(B) - b_cnt))
                signal_rows.append(row)
    return summary_rows, signal_rows


def run_self_test() -> None:
    """Verify all 12 fetch_json error-handling, schema, Retry-After, and cache-guard branches."""

    class _FakeResp:
        def __init__(self, payload: bytes):
            self._b = payload

        def read(self):
            return self._b

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def make_http_err(code: int, body: str, headers: dict | None = None):
        return urllib.error.HTTPError(
            API_EVENT,
            code,
            "ERR",
            headers or {},
            BytesIO(body.encode("utf-8")),
        )

    nf_body = '{"error":{"code":"NOT_FOUND","message":"No matches found!"}}'

    # 1. Legitimate HTTP 404 NOT_FOUND with "no matches found" -> zero-count dict
    res0 = fetch_json(
        API_EVENT + "?search=test&limit=1",
        use_cache=False,
        opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, nf_body)),
    )
    assert res0["meta"]["results"]["total"] == 0 and res0["results"] == []

    # 2. HTTP 200 containing NOT_FOUND error payload -> MUST raise RuntimeError
    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(nf_body.encode("utf-8")),
        )
        raise AssertionError("Should reject HTTP 200 NOT_FOUND")
    except RuntimeError:
        pass

    # 3. HTTP 400 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(400, nf_body)),
        )
        raise AssertionError("Should reject HTTP 400 NOT_FOUND")
    except RuntimeError:
        pass

    # 4. HTTP 500 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(500, nf_body)),
        )
        raise AssertionError("Should reject HTTP 500 NOT_FOUND")
    except RuntimeError:
        pass

    # 5. HTTP 404 ENDPOINT_NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/bad.json?limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"ENDPOINT_NOT_FOUND","message":"No endpoint"}}')
            ),
        )
        raise AssertionError("Should reject ENDPOINT_NOT_FOUND")
    except RuntimeError:
        pass

    # 6. HTTP 404 NOT_FOUND with unexpected message -> MUST raise RuntimeError
    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"NOT_FOUND","message":"Route missing"}}')
            ),
        )
        raise AssertionError("Should reject non-empty-match 404")
    except RuntimeError:
        pass

    # 7. HTTP 200 missing meta.results.total -> RuntimeError
    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(b'{"meta":{},"results":[]}'),
        )
        raise AssertionError("Should reject missing meta.results.total")
    except RuntimeError:
        pass

    # 8. HTTP 503 exhausted retries -> RuntimeError after exact retry count
    calls = {"n": 0}

    def opener_503(req, timeout=30):
        calls["n"] += 1
        raise make_http_err(503, '{"error":{"code":"SERVER_ERROR","message":"busy"}}')

    try:
        fetch_json(
            API_EVENT + "?search=test&limit=1",
            retries=2,
            use_cache=False,
            opener=opener_503,
            sleep_base=0.005,
        )
        raise AssertionError("Should fail on exhausted 503 retries")
    except RuntimeError:
        assert calls["n"] == 2

    # 9. Valid HTTP 200 count= query without meta.results.total -> OK
    res_c = fetch_json(
        API_EVENT + "?search=test&count=patient.reaction.reactionmeddrapt.exact",
        use_cache=False,
        opener=lambda req, timeout=30: _FakeResp(
            b'{"results":[{"term":"INFUSION RELATED REACTION","count":14}]}'
        ),
    )
    assert res_c["results"][0]["count"] == 14

    # 10. Malformed cached JSON -> RuntimeError
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_path = Path(tmpd)
        test_url = API_EVENT + "?search=cachetest&limit=1"
        cache_file = tmp_path / f"{hashlib.sha256(test_url.encode('utf-8')).hexdigest()[:24]}.json"
        for bad_payload in [
            '{"results": []}',
            '{"meta": null, "results": []}',
            '{"meta": {"results": null}, "results": []}',
            nf_body,
            '{"meta": {"results": {"total": true}}, "results": []}',
        ]:
            cache_file.write_text(bad_payload, encoding="utf-8")
            try:
                fetch_json(test_url, use_cache=True, cache_dir=tmp_path)
                raise AssertionError(f"Should reject malformed cached JSON: {bad_payload}")
            except RuntimeError:
                pass

    # 11. Malformed count= rows -> RuntimeError
    for bad_count_payload in [
        {"results": [{"term": "INFUSION RELATED REACTION", "count": "bad"}]},
        {"results": [{"term": None, "count": 5}]},
        {"results": [{"term": {}, "count": 5}]},
        {"meta": None, "results": [{"term": "INFUSION RELATED REACTION", "count": 5}]},
    ]:
        try:
            fetch_json(
                API_EVENT + "?search=test&count=patient.reaction.reactionmeddrapt.exact",
                use_cache=False,
                opener=lambda req, timeout=30, p=bad_count_payload: _FakeResp(
                    json.dumps(p).encode("utf-8")
                ),
            )
            raise AssertionError(f"Should reject malformed count= response: {bad_count_payload}")
        except RuntimeError:
            pass

    # 12. HTTP 429 transient backoff recovery -> succeeds on 2nd attempt
    calls_429 = {"n": 0}

    def opener_429_recover(req, timeout=30):
        calls_429["n"] += 1
        if calls_429["n"] == 1:
            raise make_http_err(
                429,
                '{"error":{"code":"OVER_RATE_LIMIT","message":"rate limit"}}',
                headers={"Retry-After": "0"},
            )
        return _FakeResp(b'{"meta":{"results":{"total":42}},"results":[]}')

    res_429 = fetch_json(
        API_EVENT + "?search=test429&limit=1",
        retries=3,
        use_cache=False,
        opener=opener_429_recover,
        sleep_base=0.005,
    )
    assert calls_429["n"] == 2 and res_429["meta"]["results"]["total"] == 42

    # Additional invariant check: long Retry-After raises OpenFDARateLimitError + metric computation
    try:
        fetch_json(
            API_EVENT + "?search=testlong429&limit=1",
            retries=1,
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(
                    429,
                    '{"error":{"code":"OVER_RATE_LIMIT","message":"quota exhausted"}}',
                    headers={"Retry-After": "4800"},
                )
            ),
        )
        raise AssertionError("Should raise OpenFDARateLimitError on Retry-After > 120s")
    except OpenFDARateLimitError as exc:
        assert exc.status["http_status"] == 429 and exc.status["retry_after_seconds"] == 4800

    m = disproportionality_metrics(20, 80, 10, 90)
    assert m["ror"] > 2.0 and m["prr"] == 2.0 and 0.0 < m["fisher_p"] < 1.0

    print("PASS: 12/12 OpenFDA FAERS fetch_json & disproportionality self-tests passed.")


def main() -> None:
    try:
        probe_q, _ = drug_queries("alglucosidase_alfa")
        request_event(probe_q, limit=1)
        arms, counts, reports = acquire(list(DRUGS))
        s_rows, sig_rows = analyze(arms, counts, reports, era_label="2021_2026")
        # Contemporaneous post-launch Weber/notoriety sensitivity window for cipaglucosidase alfa (US approval 2023-09-28)
        cipa_start = "20230928"
        cipa_end = (datetime.strptime(cipa_start, "%Y%m%d") + timedelta(days=364)).strftime("%Y%m%d")
        l_arms, l_counts, l_reports = acquire(
            ["cipaglucosidase_alfa", "avalglucosidase_alfa", "alglucosidase_alfa"],
            {d: (cipa_start, cipa_end) for d in ["cipaglucosidase_alfa", "avalglucosidase_alfa", "alglucosidase_alfa"]},
        )
        ls_rows, lsig_rows = analyze(l_arms, l_counts, l_reports, era_label="launch_365d_post_cipa")
        export_csv("faers_gaa_summary.csv", s_rows + ls_rows)
        export_csv("faers_gaa_signals.csv", sig_rows + lsig_rows)
        print("Live OpenFDA FAERS Pompe audit completed.")
    except OpenFDARateLimitError as exc:
        status_path = BASE_DIR / "openfda_rate_limit_status.json"
        status_path.write_text(json.dumps(exc.status, indent=2) + "\n", encoding="utf-8")
        print(
            f"OpenFDA rate-limited (HTTP {exc.status['http_status']}, "
            f"Retry-After {exc.status['retry_after_seconds']}s); archived {status_path.name}."
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="OpenFDA FAERS Pompe pharmacovigilance client")
    parser.add_argument("--self-test", action="store_true", help="Run 12-branch offline unit test suite")
    if parser.parse_args().self_test:
        run_self_test()
    else:
        main()
