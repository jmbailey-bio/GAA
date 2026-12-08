"""Local, atomic snapshots of public primary-source responses using certifi SSL."""

from __future__ import annotations

import json
import os
import ssl
import tempfile
import time
import urllib.error
import urllib.request
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from urllib.parse import urlencode

import certifi

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / ".cache"
EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SSL_CTX = ssl.create_default_context(cafile=certifi.where())
UA = "GAA-Pompe-research/1.0"
_LAST_NCBI_TS = 0.0


def fmt_dec(val: float | int | str | Decimal, places: int = 2) -> str:
    """Exact Decimal ROUND_HALF_UP formatting for every reported display number."""
    d = Decimal(str(val))
    q = Decimal("1") if places == 0 else Decimal("1." + "0" * places)
    return str(d.quantize(q, rounding=ROUND_HALF_UP))


def fetch(url: str, name: str, post: dict | None = None, retries: int = 6, timeout: int = 60) -> Path:
    """Fetch a URL atomically into .cache/<name> using certifi SSL and polite backoff."""
    global _LAST_NCBI_TS
    dest = CACHE / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest

    data = json.dumps(post).encode("utf-8") if post is not None else None
    headers = {"User-Agent": UA}
    if post is not None:
        headers["Content-Type"] = "application/json"

    last_exc: Exception | None = None
    for attempt in range(retries):
        is_ncbi = (
            url.startswith(EUTIL)
            or "ncbi.nlm.nih.gov" in url
            or "pubchem.ncbi.nlm.nih.gov" in url
        )
        if is_ncbi:
            now = time.monotonic()
            wait_s = 0.45 - (now - _LAST_NCBI_TS)
            if wait_s > 0:
                time.sleep(wait_s)
            _LAST_NCBI_TS = time.monotonic()

        req = urllib.request.Request(url, data=data, headers=headers)
        try:
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=timeout) as resp:
                payload = resp.read()
            with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
                tmp_path = Path(tmp.name)
                tmp.write(payload)
            os.replace(tmp_path, dest)
            return dest
        except urllib.error.HTTPError as exc:
            last_exc = exc
            if exc.code in (429, 500, 502, 503, 504):
                ra = exc.headers.get("Retry-After") if exc.headers else None
                wait = float(ra) if (ra and str(ra).isdigit()) else min(20.0, 1.5 * (2**attempt))
                time.sleep(wait)
                continue
            raise
        except Exception as exc:
            last_exc = exc
            time.sleep(min(15.0, 1.5 * (attempt + 1)))
    raise RuntimeError(f"Failed to fetch {url} after {retries} attempts: {last_exc}")


def eutil(endpoint: str, name: str, **params) -> Path:
    return fetch(EUTIL + endpoint + ".fcgi?" + urlencode(params), name)


def esearch(db: str, term: str, name: str, limit: int = 500) -> list[str]:
    data = json.loads(
        eutil("esearch", name, db=db, term=term, retmode="json", retmax=limit).read_text(encoding="utf-8")
    )["esearchresult"]
    if data.get("errorlist") or data.get("error"):
        raise ValueError(data)
    return data["idlist"]


def table(block, category: str) -> list[dict[str, str]]:
    cols = block.get_mmcif_category(category)
    if not cols:
        return []
    return [dict(zip(cols, row)) for row in zip(*cols.values())]


def uniprot_sequence(accession: str) -> str:
    """Fetch canonical UniProtKB sequence via EMBL-EBI Proteins API (with rest.uniprot.org fallback)."""
    try:
        data = json.loads(
            fetch(
                f"https://www.ebi.ac.uk/proteins/api/proteins/{accession}.json",
                f"uniprot/{accession}_ebi.json",
            ).read_text(encoding="utf-8")
        )
        return data["sequence"]["sequence"]
    except Exception:
        data = json.loads(
            fetch(
                f"https://rest.uniprot.org/uniprotkb/{accession}.json",
                f"uniprot/{accession}.json",
            ).read_text(encoding="utf-8")
        )
        return data["sequence"]["value"]
