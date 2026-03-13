"""Data acquisition module for fetching public microbiome datasets.

Searches NCBI GEO for autism microbiome studies and downloads
OTU tables and metadata for analysis.
"""

import argparse
import json
import logging
import os
import sys
import time
import xml.etree.ElementTree as ET

import requests

from utils import ensure_dirs

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# NCBI E-utilities base URL
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def search_geo(query, max_results=20):
    """Search GEO DataSets for microbiome studies related to a query.

    Parameters
    ----------
    query : str
        Search query, e.g. "autism microbiome 16S"
    max_results : int
        Maximum number of results to return.

    Returns
    -------
    list of dict
        Each dict contains 'id', 'accession', 'title', 'summary'.
    """
    logger.info("Searching GEO for: %s", query)

    # Step 1: Search for GEO DataSet IDs
    search_url = f"{EUTILS_BASE}/esearch.fcgi"
    params = {
        "db": "gds",
        "term": query,
        "retmax": max_results,
        "retmode": "json",
    }

    resp = requests.get(search_url, params=params, timeout=30)
    resp.raise_for_status()
    data = resp.json()

    id_list = data.get("esearchresult", {}).get("idlist", [])
    if not id_list:
        logger.warning("No GEO results found for query: %s", query)
        return []

    logger.info("Found %d GEO records", len(id_list))

    # Step 2: Fetch summaries for each ID
    summary_url = f"{EUTILS_BASE}/esummary.fcgi"
    params = {
        "db": "gds",
        "id": ",".join(id_list),
        "retmode": "json",
    }

    resp = requests.get(summary_url, params=params, timeout=30)
    resp.raise_for_status()
    summaries = resp.json().get("result", {})

    results = []
    for gds_id in id_list:
        info = summaries.get(gds_id, {})
        results.append({
            "id": gds_id,
            "accession": info.get("accession", ""),
            "title": info.get("title", ""),
            "summary": info.get("summary", ""),
            "gpl": info.get("gpl", ""),
            "gse": info.get("gse", ""),
            "n_samples": info.get("n_samples", ""),
            "taxon": info.get("taxon", ""),
        })

    return results


def search_geo_series(query, max_results=20):
    """Search GEO for Series (GSE) records.

    Series records are often more useful than DataSets for downloading
    supplementary files (OTU tables, etc.).
    """
    logger.info("Searching GEO Series for: %s", query)

    search_url = f"{EUTILS_BASE}/esearch.fcgi"
    params = {
        "db": "gds",
        "term": f"{query} AND gse[Entry Type]",
        "retmax": max_results,
        "retmode": "json",
    }

    resp = requests.get(search_url, params=params, timeout=30)
    resp.raise_for_status()
    data = resp.json()

    id_list = data.get("esearchresult", {}).get("idlist", [])
    logger.info("Found %d GSE records", len(id_list))

    if not id_list:
        return []

    summary_url = f"{EUTILS_BASE}/esummary.fcgi"
    params = {
        "db": "gds",
        "id": ",".join(id_list),
        "retmode": "json",
    }

    resp = requests.get(summary_url, params=params, timeout=30)
    resp.raise_for_status()
    summaries = resp.json().get("result", {})

    results = []
    for gds_id in id_list:
        info = summaries.get(gds_id, {})
        accession = info.get("accession", "")
        # Extract GSE number for download URLs
        gse = info.get("gse", accession.replace("GSE", ""))
        results.append({
            "id": gds_id,
            "accession": accession,
            "title": info.get("title", ""),
            "summary": info.get("summary", ""),
            "n_samples": info.get("n_samples", ""),
            "gse": gse,
        })

    return results


def download_geo_supplementary(gse_accession, output_dir=None):
    """Download supplementary files for a GEO Series.

    Many microbiome studies include OTU tables as supplementary files.

    Parameters
    ----------
    gse_accession : str
        GEO Series accession, e.g. "GSE113690"
    output_dir : str
        Directory to save files. Defaults to data/raw/.
    """
    if output_dir is None:
        output_dir = os.path.join(BASE_DIR, "data", "raw")
    os.makedirs(output_dir, exist_ok=True)

    # GEO FTP-style HTTPS URL for supplementary files
    gse_prefix = gse_accession[:6] + "nnn"
    url = (
        f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse_prefix}/"
        f"{gse_accession}/suppl/"
    )

    logger.info("Fetching supplementary file listing from: %s", url)

    try:
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
    except requests.RequestException as e:
        logger.error("Failed to access supplementary files for %s: %s", gse_accession, e)
        return []

    # Parse the directory listing for file links
    # The NCBI FTP-over-HTTPS returns an HTML directory listing
    downloaded = []
    lines = resp.text.split("\n")
    for line in lines:
        if 'href="' in line:
            start = line.index('href="') + 6
            end = line.index('"', start)
            filename = line[start:end]
            if filename.startswith("GSE") or filename.startswith("GSM"):
                file_url = url + filename
                local_path = os.path.join(output_dir, filename)
                if os.path.exists(local_path):
                    logger.info("Already downloaded: %s", filename)
                    downloaded.append(local_path)
                    continue
                logger.info("Downloading: %s", filename)
                try:
                    file_resp = requests.get(file_url, timeout=120)
                    file_resp.raise_for_status()
                    with open(local_path, "wb") as f:
                        f.write(file_resp.content)
                    downloaded.append(local_path)
                    time.sleep(0.5)  # be polite to NCBI servers
                except requests.RequestException as e:
                    logger.warning("Failed to download %s: %s", filename, e)

    logger.info("Downloaded %d files for %s", len(downloaded), gse_accession)
    return downloaded


def save_search_results(results, filename="geo_search_results.json"):
    """Save search results to a JSON file for reference."""
    output_path = os.path.join(BASE_DIR, "data", "metadata", filename)
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w") as f:
        json.dump(results, f, indent=2)
    logger.info("Saved search results to %s", output_path)


def main():
    parser = argparse.ArgumentParser(
        description="Search and download public microbiome datasets from GEO"
    )
    parser.add_argument(
        "--search", type=str, default="autism microbiome 16S",
        help="Search query for GEO"
    )
    parser.add_argument(
        "--max-results", type=int, default=20,
        help="Maximum number of search results"
    )
    parser.add_argument(
        "--download", type=str, nargs="*",
        help="GSE accession(s) to download supplementary files for"
    )
    parser.add_argument(
        "--list-only", action="store_true",
        help="Only list search results, don't download"
    )

    args = parser.parse_args()
    ensure_dirs()

    # Search GEO
    results = search_geo(args.search, max_results=args.max_results)
    series_results = search_geo_series(args.search, max_results=args.max_results)

    all_results = {"datasets": results, "series": series_results}
    save_search_results(all_results)

    print(f"\n{'='*70}")
    print(f"GEO Search Results for: {args.search}")
    print(f"{'='*70}\n")

    if results:
        print("--- DataSets ---")
        for r in results:
            print(f"  {r['accession']:12s} | {r.get('n_samples', '?'):>4s} samples | {r['title'][:60]}")
        print()

    if series_results:
        print("--- Series (GSE) ---")
        for r in series_results:
            print(f"  {r['accession']:12s} | {r.get('n_samples', '?'):>4s} samples | {r['title'][:60]}")
        print()

    if args.list_only:
        return

    # Download if requested
    if args.download:
        for gse in args.download:
            download_geo_supplementary(gse)


if __name__ == "__main__":
    main()
