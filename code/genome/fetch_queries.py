"""Download the query protein sequences listed in query_proteins.tsv.

Reads the table, fetches each sequence from NCBI Protein or UniProt, checks
that the returned record is the protein the table says it is, and writes one
FASTA file with all of them plus a small report.

    .venv/bin/python code/genome/fetch_queries.py            # from the repository root
    .venv/bin/python code/genome/fetch_queries.py --dry-run  # list what would be fetched

Standard library only. Output goes to data/reference/ (not tracked): the
sequences are re-downloadable, and the table is the record of what was used.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TABLE = HERE / "query_proteins.tsv"
OUT_DIR = REPO / "data" / "reference"
URLS = {
    "ncbi": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id={acc}",
    "uniprot": "https://rest.uniprot.org/uniprotkb/{acc}.fasta",
}


def read_table() -> list[dict]:
    with TABLE.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fetch(database: str, accession: str) -> str:
    request = urllib.request.Request(URLS[database].format(acc=accession),
                                     headers={"User-Agent": "fuling-voc-genes/0.1"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode()


def parse_fasta(text: str) -> tuple[str, str]:
    lines = [ln.strip() for ln in text.strip().splitlines() if ln.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError("not a FASTA record")
    if sum(ln.startswith(">") for ln in lines) != 1:
        raise ValueError("expected exactly one record")
    return lines[0][1:], "".join(lines[1:])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    rows = read_table()
    if args.dry_run:
        for r in rows:
            print(f"{r['id']:8s} {r['database']:8s} {r['accession']:14s} {r['protein']} ({r['organism']})")
        print(f"{len(rows)} sequences; nothing fetched")
        return 0

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    records, report, failed = [], [], 0
    for r in rows:
        try:
            header, seq = parse_fasta(fetch(r["database"], r["accession"]))
            ok = r["expect"].lower() in header.lower()
            status = "ok" if ok else "MISMATCH"
        except (urllib.error.URLError, ValueError, TimeoutError) as err:
            header, seq, status = str(err), "", "FAILED"
        failed += status != "ok"
        report.append((r["id"], r["accession"], status, len(seq), header[:90]))
        if status == "ok":
            records.append(f">{r['id']} {r['accession']} {r['protein']} [{r['organism']}]\n"
                           + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)))
        print(f"{r['id']:8s} {r['accession']:14s} {status:9s} {len(seq):5d} aa  {header[:70]}")
        time.sleep(0.4)  # NCBI asks for at most three requests a second without a key

    (OUT_DIR / "query_proteins.faa").write_text("\n".join(records) + "\n")
    with (OUT_DIR / "query_proteins_report.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["id", "accession", "status", "length_aa", "returned_header"])
        writer.writerows(report)
    print(f"\n{len(records)} of {len(rows)} written to {OUT_DIR.relative_to(REPO)}/query_proteins.faa")
    if failed:
        print(f"{failed} not ok: a MISMATCH means the accession returned a different protein; "
              "do not use it until the table is corrected.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
