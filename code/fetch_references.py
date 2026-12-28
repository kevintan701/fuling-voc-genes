"""Download the open-access papers listed in references/sources.tsv.

Reads the DOI and PMCID of every source cited by the project site and fetches
the copies that are openly licensed, into references/papers/<key>.pdf.

Papers that are not open access are skipped and reported. They are not
redistributed with this repository; obtain them through your own or your
institution's subscription.

    python3 code/fetch_references.py --dry-run
    python3 code/fetch_references.py --email you@example.org
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "references" / "sources.tsv"
OUTDIR = ROOT / "references" / "papers"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextPDF"
UNPAYWALL = "https://api.unpaywall.org/v2/{doi}?email={email}"
UA = "fuling-voc-genes reference fetcher"


def get(url: str, timeout: int = 60) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def unpaywall_pdf(doi: str, email: str) -> str | None:
    try:
        rec = json.loads(get(UNPAYWALL.format(doi=doi, email=email), 30))
    except (urllib.error.URLError, json.JSONDecodeError, TimeoutError):
        return None
    loc = rec.get("best_oa_location") or {}
    return loc.get("url_for_pdf")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--email", help="address for the Unpaywall API; without it only PubMed Central is tried")
    ap.add_argument("--dry-run", action="store_true", help="report what would be fetched, download nothing")
    args = ap.parse_args()

    rows = list(csv.DictReader(SOURCES.open(encoding="utf-8"), delimiter="\t"))
    OUTDIR.mkdir(parents=True, exist_ok=True)
    got, skipped, failed = [], [], []

    for row in rows:
        key, doi, pmcid = row["key"], row["doi"].strip(), row["pmcid"].strip()
        dest = OUTDIR / f"{key}.pdf"
        if dest.exists():
            skipped.append((key, "already here"))
            continue
        url = EPMC.format(pmcid=pmcid) if pmcid else (
            unpaywall_pdf(doi, args.email) if (doi and args.email) else None)
        if not url:
            skipped.append((key, "no open copy found" if doi else "no DOI on record"))
            continue
        if args.dry_run:
            got.append((key, url))
            continue
        try:
            data = get(url)
        except (urllib.error.URLError, TimeoutError) as exc:
            failed.append((key, str(exc)))
            continue
        if not data.startswith(b"%PDF"):
            failed.append((key, "response was not a PDF"))
            continue
        dest.write_bytes(data)
        got.append((key, f"{len(data) // 1024} kB"))
        time.sleep(1)

    for name, items in (("fetched", got), ("skipped", skipped), ("failed", failed)):
        print(f"\n{name}: {len(items)}")
        for key, note in items:
            print(f"  {key:14s} {note}")
    print("\nPapers that are not open access are not distributed here; use your own access.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
